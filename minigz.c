/* A gzip reader; see minigz.h for the API.
 *
 * Each gzFile owns one input buffer and one output buffer. A gzip member is inflated into the output
 * buffer about 64kb at a time; the buffer also keeps the preceding 32kb as the deflate window.
 * gzread() copies from there. The hot loop is mgz_huff_impl(). It uses a 64-bit bit buffer refilled without
 * branches, decodes a symbol together with its extra bits in one table lookup and copies matches 16
 * bytes at a time. CRC32 is computed with carry-less multiplication where the CPU provides it.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <fcntl.h>
#include <unistd.h>
#include "minigz.h"

#define MGZ_ISIZE 0x10000 // input buffer size
#define MGZ_OSIZE 0x10000 // output decoded per round; the output buffer also keeps the window in front of it
#define MGZ_WSIZE 0x8000  // deflate window size
#define MGZ_IPAD  1024    // input margin; must exceed the longest block header (<600 bytes)
#define MGZ_OPAD  320     // output margin; must exceed 3 literals + the longest match (258) + a 32-byte copy overrun
#define MGZ_LBITS 11      // root bits of the literal/length table
#define MGZ_DBITS 8       // root bits of the distance table

// A complete code over n symbols needs at most n/2 subtables, each of at most 1<<(15-root_bits) entries
#define MGZ_LSIZE ((1 << MGZ_LBITS) + 144 * (1 << (15 - MGZ_LBITS)))
#define MGZ_DSIZE ((1 << MGZ_DBITS) + 16 * (1 << (15 - MGZ_DBITS)))

// error codes, the same as zlib
#define MGZ_ERRNO      (-1)
#define MGZ_DATA_ERROR (-3)
#define MGZ_BUF_ERROR  (-5) // truncated input

enum { MGZ_LOOK = 0, MGZ_COPY, MGZ_INFLATE };    // gzFile_s::mode
enum { MGZ_B_NONE = 0, MGZ_B_STORED, MGZ_B_HUFF }; // gzFile_s::btype
enum { MGZ_K_PRE = 0, MGZ_K_LIT, MGZ_K_DIST };   // code kinds for mgz_build()

#if defined(__GNUC__) || defined(__clang__)
#define MGZ_UNLIKELY(x) __builtin_expect(!!(x), 0)
#define MGZ_FORCE_INLINE inline __attribute__((always_inline))
#else
#define MGZ_UNLIKELY(x) (x)
#define MGZ_FORCE_INLINE inline
#endif

// On x86-64, the hot loop is compiled a second time with BMI2, which has cheaper shifts, and that
// version is used if the CPU supports it. This is not needed if BMI2 is already enabled by compiler flags.
#if defined(__x86_64__) && !defined(__BMI2__) && (defined(__GNUC__) || defined(__clang__))
#define MGZ_BMI2 __attribute__((target("bmi2")))
#endif

struct gzFile_s {
	int fd, mode, err, eof, seen_gz;
	const uint8_t *rd, *rd_end; // decoded data not returned to the caller yet
	// Input. [in,in_end) is unread and in_lim=in_end-MGZ_IPAD. At the end of file, in_end is followed by MGZ_IPAD zeros.
	uint8_t *ibuf;
	const uint8_t *in, *in_end, *in_lim;
	int in_eof;
	uint64_t bb; // bit buffer; the lowest bit comes first
	uint32_t bc; // number of bits in bb; these bits immediately precede "in"
	// Output. Decoded bytes of the current member are in [hist,out); decoding stops beyond out_lim.
	uint8_t *obuf, *out, *out_lim;
	const uint8_t *hist;
	// state of the current gzip member and deflate block
	int btype, last, fixed, hw_crc, hw_bmi2;
	uint32_t stored, crc, isize;
	uint32_t ltab[MGZ_LSIZE], dtab[MGZ_DSIZE], crc_tab[8][256];
};

#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
#define MGZ_BE
#endif

static inline uint64_t mgz_le64(const uint8_t *p)
{
	uint64_t x;
	memcpy(&x, p, 8);
#ifdef MGZ_BE
	x = __builtin_bswap64(x);
#endif
	return x;
}

static inline void mgz_put64(uint8_t *p, uint64_t x)
{
#ifdef MGZ_BE
	x = __builtin_bswap64(x);
#endif
	memcpy(p, &x, 8);
}

static inline uint32_t mgz_le32(const uint8_t *p)
{
	return p[0] | p[1] << 8 | p[2] << 16 | (uint32_t)p[3] << 24;
}

/*********
 * CRC32 *
 *********/

// Carry-less multiplication for folding. On x86-64 and Linux/arm64, the function using it is compiled
// with the CPU feature enabled regardless of compiler flags and is only called if the CPU has the feature.
#if defined(MGZ_BE) || !(defined(__GNUC__) || defined(__clang__))
#define mgz_has_clmul() 0
#elif defined(__x86_64__)
#include <immintrin.h>
#define MGZ_CLMUL __attribute__((target("pclmul")))
#define mgz_has_clmul() (__builtin_cpu_supports("pclmul") != 0)
typedef __m128i mgz_v128_t;
#define mgz_ld(p)        _mm_loadu_si128((const __m128i*)(p))
#define mgz_st(p, x)     _mm_storeu_si128((__m128i*)(p), x)
#define mgz_set(lo, hi)  _mm_set_epi64x(hi, lo)
#define mgz_xor(x, y)    _mm_xor_si128(x, y)
#define mgz_mul_lo(x, y) _mm_clmulepi64_si128(x, y, 0x00)
#define mgz_mul_hi(x, y) _mm_clmulepi64_si128(x, y, 0x11)
#elif defined(__aarch64__) && (defined(__ARM_FEATURE_AES) || (defined(__linux__) && (defined(__clang__) ? __clang_major__ >= 16 : __GNUC__ >= 6)))
#include <arm_neon.h>
#if defined(__ARM_FEATURE_AES) // enabled at compile time; always the case on macOS
#define MGZ_CLMUL
#define mgz_has_clmul() 1
#else
#include <sys/auxv.h>
#ifdef __clang__
#define MGZ_CLMUL __attribute__((target("aes")))
#else
#define MGZ_CLMUL __attribute__((target("+crypto")))
#endif
#define mgz_has_clmul() ((getauxval(AT_HWCAP) & (1 << 4)) != 0) // HWCAP_PMULL
#endif
typedef uint64x2_t mgz_v128_t;
#define mgz_ld(p)        vreinterpretq_u64_u8(vld1q_u8(p))
#define mgz_st(p, x)     vst1q_u8(p, vreinterpretq_u8_u64(x))
#define mgz_set(lo, hi)  vcombine_u64(vcreate_u64(lo), vcreate_u64(hi))
#define mgz_xor(x, y)    veorq_u64(x, y)
#define mgz_mul_lo(x, y) vreinterpretq_u64_p128(vmull_p64((poly64_t)vgetq_lane_u64(x, 0), (poly64_t)vgetq_lane_u64(y, 0)))
#define mgz_mul_hi(x, y) vreinterpretq_u64_p128(vmull_high_p64(vreinterpretq_p64_u64(x), vreinterpretq_p64_u64(y)))
#else
#define mgz_has_clmul() 0
#endif

// The functions below work on the CRC register, which is the bitwise NOT of the CRC value

static void mgz_crc_init(gzFile fp) // generate tables for slicing-by-8
{
	uint32_t i, k, c;
	for (i = 0; i < 256; ++i) {
		for (c = i, k = 0; k < 8; ++k)
			c = c & 1 ? 0xedb88320u ^ c >> 1 : c >> 1;
		fp->crc_tab[0][i] = c;
	}
	for (i = 0; i < 256; ++i)
		for (k = 1; k < 8; ++k)
			fp->crc_tab[k][i] = fp->crc_tab[0][fp->crc_tab[k-1][i] & 0xff] ^ fp->crc_tab[k-1][i] >> 8;
}

static uint32_t mgz_crc_sw(gzFile fp, uint32_t crc, const uint8_t *p, size_t n)
{
	uint32_t (*const t)[256] = fp->crc_tab;
	for (; n >= 8; p += 8, n -= 8) {
		uint64_t x = mgz_le64(p) ^ crc;
		crc = t[7][x & 0xff] ^ t[6][x >> 8 & 0xff] ^ t[5][x >> 16 & 0xff] ^ t[4][x >> 24 & 0xff]
			^ t[3][x >> 32 & 0xff] ^ t[2][x >> 40 & 0xff] ^ t[1][x >> 48 & 0xff] ^ t[0][x >> 56];
	}
	for (; n > 0; --n)
		crc = t[0][(crc ^ *p++) & 0xff] ^ crc >> 8;
	return crc;
}

#ifdef MGZ_CLMUL
// Fold n bytes into 16 bytes that give the same CRC when starting from a zero register. Require n>=64 and n%16==0.
// See Gopal et al (2009) Fast CRC computation for generic polynomials using PCLMULQDQ instruction
MGZ_CLMUL static void mgz_crc_fold(uint32_t crc, const uint8_t *p, size_t n, uint8_t r[16])
{
#define mgz_fold(x, k, y) mgz_xor(mgz_xor(mgz_mul_lo(x, k), mgz_mul_hi(x, k)), y)
	const mgz_v128_t k4 = mgz_set(0x154442bd4ull, 0x1c6e41596ull); // to fold across 64 bytes
	const mgz_v128_t k1 = mgz_set(0x1751997d0ull, 0x0ccaa009eull); // to fold across 16 bytes
	mgz_v128_t x0 = mgz_xor(mgz_ld(p), mgz_set(crc, 0)), x1 = mgz_ld(p + 16), x2 = mgz_ld(p + 32), x3 = mgz_ld(p + 48);
	for (p += 64, n -= 64; n >= 64; p += 64, n -= 64) {
		x0 = mgz_fold(x0, k4, mgz_ld(p));
		x1 = mgz_fold(x1, k4, mgz_ld(p + 16));
		x2 = mgz_fold(x2, k4, mgz_ld(p + 32));
		x3 = mgz_fold(x3, k4, mgz_ld(p + 48));
	}
	x0 = mgz_fold(x0, k1, x1);
	x0 = mgz_fold(x0, k1, x2);
	x0 = mgz_fold(x0, k1, x3);
	for (; n >= 16; p += 16, n -= 16)
		x0 = mgz_fold(x0, k1, mgz_ld(p));
	mgz_st(r, x0);
}
#endif

static uint32_t mgz_crc32(gzFile fp, uint32_t crc, const uint8_t *p, size_t n)
{
	crc = ~crc;
#ifdef MGZ_CLMUL
	if (fp->hw_crc && n >= 64) {
		uint8_t r[16];
		size_t k = n & ~(size_t)15;
		mgz_crc_fold(crc, p, k, r);
		crc = mgz_crc_sw(fp, 0, r, 16), p += k, n -= k;
	}
#endif
	return ~mgz_crc_sw(fp, crc, p, n);
}

/*********
 * Input *
 *********/

// Move unread input to the start of the buffer and read more. Without an error, this leaves more
// than MGZ_IPAD bytes in the buffer, or reaches the end of file and pads the input with zeros.
static int mgz_load(gzFile fp)
{
	size_t keep = fp->bc >> 3, n; // bytes in the bit buffer are kept as they may be given back later
	if (fp->in_eof) return 0;
	n = fp->in_end - (fp->in - keep);
	memmove(fp->ibuf, fp->in - keep, n);
	fp->in = fp->ibuf + keep, fp->in_end = fp->ibuf + n;
	while (fp->in_end - fp->in <= MGZ_IPAD) {
		ssize_t k = read(fp->fd, fp->ibuf + n, MGZ_ISIZE - n);
		if (k < 0 && errno == EINTR) continue;
		if (k < 0) return fp->err = MGZ_ERRNO;
		if (k == 0) {
			fp->in_eof = 1;
			memset(fp->ibuf + n, 0, MGZ_IPAD);
			break;
		}
		n += k, fp->in_end += k;
	}
	fp->in_lim = fp->in_end - MGZ_IPAD;
	return 0;
}

static inline int mgz_need(gzFile fp, int n) // make sure n<=MGZ_IPAD bytes are available
{
	if (fp->in_end - fp->in >= n) return 0;
	return mgz_load(fp) == 0 && fp->in_end - fp->in >= n ? 0 : -1;
}

static int mgz_skip(gzFile fp, int n) // skip n bytes, or through the next NUL if n<0
{
	while (n != 0) {
		size_t k = fp->in_end - fp->in;
		if (k == 0) {
			if (mgz_need(fp, 1) < 0) return -1;
		} else if (n > 0) {
			k = k < (size_t)n ? k : (size_t)n;
			fp->in += k, n -= (int)k;
		} else {
			const uint8_t *q = (const uint8_t*)memchr(fp->in, 0, k);
			fp->in = q ? q + 1 : fp->in_end;
			if (q) n = 0;
		}
	}
	return 0;
}

// True if more bits have been taken than the file has. This may only happen in the zero padding.
static inline int mgz_overrun(const uint8_t *in, const uint8_t *in_end, uint32_t bc)
{
	return in > in_end && (uint64_t)(in - in_end) * 8 > bc;
}

/******************
 * Huffman tables *
 ******************/

/* A table entry is a 32-bit integer. A code no longer than the root bits is decoded with one lookup:
 *
 *   literal:      byte<<16 | MGZ_LIT | len
 *   length:       (base-3)<<16 | len<<8 | (len + n_extra_bits)
 *   lit+length:   byte<<24 | (base-3)<<16 | MGZ_PRE | (len1+len2)<<8 | (len1 + len2 + n_extra_bits)
 *   distance:     base<<16 | len<<8 | (len + n_extra_bits)
 *   end of block: MGZ_EXC | MGZ_EOB | len
 *   invalid:      MGZ_EXC
 *   subtable:     offset<<16 | MGZ_EXC | MGZ_SUB | subtable_bits<<8 | root_bits
 *
 * where len is the code length. The lowest 8 bits are always the number of bits to take from the bit
 * buffer. The third form is a literal followed by a match length when both codes fit in the root bits
 * together. As most matches follow zero or one literal, this saves a lookup and a poorly predicted
 * branch. A code longer than the root bits leads to a subtable whose entries are in the same format
 * except that len is the code length minus the root bits. The design follows libdeflate.
 */
#define MGZ_EXC 0x8000u
#define MGZ_LIT 0x4000u
#define MGZ_SUB 0x2000u // with MGZ_EXC
#define MGZ_EOB 0x1000u // with MGZ_EXC
#define MGZ_PRE 0x1000u // without MGZ_EXC: a literal precedes the match

static inline uint32_t mgz_payload(int kind, int sym) // table entry without the code length
{
	static const uint16_t lbase[29] = { 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258 };
	static const uint8_t lext[29] = { 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0 };
	static const uint16_t dbase[30] = { 1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577 };
	static const uint8_t dext[30] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13 };
	if (kind == MGZ_K_PRE) return (uint32_t)sym << 16;
	if (kind == MGZ_K_DIST) return sym < 30 ? (uint32_t)dbase[sym] << 16 | dext[sym] : MGZ_EXC;
	if (sym < 256) return (uint32_t)sym << 16 | MGZ_LIT;
	if (sym == 256) return MGZ_EXC | MGZ_EOB;
	return sym < 286 ? (uint32_t)(lbase[sym - 257] - 3) << 16 | lext[sym - 257] : MGZ_EXC;
}

static inline uint32_t mgz_rev(uint32_t x, int len) // reverse the lowest len<=16 bits
{
	x = (x & 0x5555) << 1 | (x >> 1 & 0x5555);
	x = (x & 0x3333) << 2 | (x >> 2 & 0x3333);
	x = (x & 0x0f0f) << 4 | (x >> 4 & 0x0f0f);
	return ((x & 0xff) << 8 | x >> 8) >> (16 - len);
}

// Build a decoding table from code lengths. Return -1 if the lengths do not make a valid code.
static int mgz_build(uint32_t *tab, const uint8_t *lens, int n, int kind, int rbits)
{
	uint16_t cnt[16], off[16], sorted[288];
	uint32_t *sub = 0, code = 0, prefix = ~0u, next = 1u << rbits, j, k, e;
	int i, len, sbits = 0, left = 1;

	for (len = 0; len < 16; ++len) cnt[len] = 0;
	for (i = 0; i < n; ++i) ++cnt[lens[i]];
	for (len = 1, k = 0; len < 16; k += cnt[len++]) { // sort symbols by code length
		off[len] = k;
		left = (left << 1) - cnt[len];
		if (left < 0) return -1; // over-subscribed
	}
	for (i = 0; i < n; ++i)
		if (lens[i]) sorted[off[lens[i]]++] = i;
	if (left > 0) { // Incomplete. As in zlib, only an unused code or a single 1-bit code is allowed.
		if (kind == MGZ_K_PRE || k > 1 || cnt[1] != k) return -1;
		for (j = 0; j < 1u << rbits; ++j)
			tab[j] = k && !(j & 1) ? mgz_payload(kind, sorted[0]) + 0x101 : MGZ_EXC;
		return 0;
	}
	for (len = 1, i = 0; len < 16; ++len, code <<= 1) { // "code" is the canonical code of sorted[i]
		if (len > 1 && len <= rbits) // set each root entry once and double the table for each extra bit
			memcpy(tab + (1u << (len - 1)), tab, sizeof(*tab) << (len - 1));
		for (k = cnt[len]; k > 0; --k, ++i, ++code) {
			uint32_t rev = mgz_rev(code, len);
			if (len <= rbits) {
				tab[rev] = mgz_payload(kind, sorted[i]) + len * 0x101;
				continue;
			}
			if ((rev & ((1u << rbits) - 1)) != prefix) { // start a subtable covering all codes with this prefix
				int rem = (1 << (len - rbits)) - (int)k;
				for (sbits = len - rbits; rem > 0; rem = (rem << 1) - cnt[rbits + sbits]) ++sbits;
				prefix = rev & ((1u << rbits) - 1);
				tab[prefix] = next << 16 | MGZ_EXC | MGZ_SUB | sbits << 8 | rbits;
				sub = tab + next, next += 1u << sbits;
			}
			e = mgz_payload(kind, sorted[i]) + (len - rbits) * 0x101;
			for (j = rev >> rbits; j < 1u << sbits; j += 1u << (len - rbits)) sub[j] = e;
		}
	}
	if (kind == MGZ_K_LIT) { // merge a literal with the match length behind it if both fit in the root bits
		for (j = 0; j < 1u << rbits; ++j) {
			e = tab[j], len = e & 0xff, k = tab[j >> len]; // if e is a literal, k is what follows it
			if ((e & MGZ_LIT) && !(k & (MGZ_LIT | MGZ_EXC | MGZ_PRE)) && len + (k >> 8 & 15) <= (uint32_t)rbits)
				tab[j] = (e & 0xff0000) << 8 | (k & 0xff0000) | MGZ_PRE | (len + (k >> 8 & 15)) << 8 | (len + (k & 0xff));
		}
	}
	return 0;
}

/***********
 * Inflate *
 ***********/

static inline uint32_t mgz_bits(gzFile fp, int n) // read n<=16 bits; for block headers only
{
	uint32_t x;
	fp->bb |= mgz_le64(fp->in) << fp->bc, fp->in += (63 - fp->bc) >> 3, fp->bc |= 56;
	x = fp->bb & ((1u << n) - 1);
	fp->bb >>= n, fp->bc -= n;
	return x;
}

static int mgz_block_head(gzFile fp) // read a block header
{
	static const uint8_t order[19] = { 16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15 };
	uint8_t lens[320];
	int i, n, type, ret = 0;

	if (fp->in > fp->in_lim && mgz_load(fp) < 0) return MGZ_ERRNO;
	fp->last = mgz_bits(fp, 1);
	type = mgz_bits(fp, 2);
	if (type == 0) { // stored
		mgz_bits(fp, fp->bc & 7); // skip to the byte boundary
		fp->stored = mgz_bits(fp, 16);
		if (fp->stored != (mgz_bits(fp, 16) ^ 0xffff)) ret = MGZ_DATA_ERROR;
		fp->in -= fp->bc >> 3, fp->bb = 0, fp->bc = 0; // give unused bytes back
		fp->btype = MGZ_B_STORED;
	} else if (type == 1) { // fixed Huffman codes
		if (!fp->fixed) {
			memset(lens, 8, 144), memset(lens + 144, 9, 112), memset(lens + 256, 7, 24), memset(lens + 280, 8, 8);
			memset(lens + 288, 5, 32);
			mgz_build(fp->ltab, lens, 288, MGZ_K_LIT, MGZ_LBITS);
			mgz_build(fp->dtab, lens + 288, 32, MGZ_K_DIST, MGZ_DBITS);
			fp->fixed = 1;
		}
		fp->btype = MGZ_B_HUFF;
	} else if (type == 2) { // dynamic Huffman codes
		uint32_t pre[128], e;
		int nl = mgz_bits(fp, 5) + 257, nd = mgz_bits(fp, 5) + 1, rep, val;
		n = mgz_bits(fp, 4) + 4;
		memset(lens, 0, 19);
		for (i = 0; i < n; ++i) lens[order[i]] = mgz_bits(fp, 3);
		if (nl > 286 || nd > 30 || mgz_build(pre, lens, 19, MGZ_K_PRE, 7) < 0) ret = MGZ_DATA_ERROR;
		for (i = 0, n = nl + nd; ret == 0 && i < n; i += rep) {
			mgz_bits(fp, 0); // only to fill the bit buffer
			e = pre[fp->bb & 127];
			fp->bb >>= e & 0xff, fp->bc -= e & 0xff;
			e >>= 16, rep = 1, val = e;
			if (e == 16) {
				if (i == 0) ret = MGZ_DATA_ERROR;
				else rep = 3 + mgz_bits(fp, 2), val = lens[i - 1];
			} else if (e == 17) rep = 3 + mgz_bits(fp, 3), val = 0;
			else if (e == 18) rep = 11 + mgz_bits(fp, 7), val = 0;
			if (i + rep > n) ret = MGZ_DATA_ERROR;
			else memset(lens + i, val, rep);
		}
		if (ret == 0 && (lens[256] == 0 || mgz_build(fp->ltab, lens, nl, MGZ_K_LIT, MGZ_LBITS) < 0
				|| mgz_build(fp->dtab, lens + nl, nd, MGZ_K_DIST, MGZ_DBITS) < 0))
			ret = MGZ_DATA_ERROR;
		fp->fixed = 0, fp->btype = MGZ_B_HUFF;
	} else ret = MGZ_DATA_ERROR;
	return fp->in_eof && mgz_overrun(fp->in, fp->in_end, fp->bc) ? MGZ_BUF_ERROR : ret;
}

static int mgz_stored(gzFile fp) // copy a stored block; return 0 if finished, 1 if the output is full or <0 on error
{
	while (fp->stored > 0) {
		size_t n = fp->in_end - fp->in, room = fp->out_lim + 1 - fp->out;
		if (fp->out > fp->out_lim) return 1;
		if (n == 0) {
			if (mgz_need(fp, 1) < 0) return fp->err ? fp->err : MGZ_BUF_ERROR;
			continue;
		}
		n = n < room ? n : room;
		n = n < fp->stored ? n : fp->stored;
		memcpy(fp->out, fp->in, n);
		fp->in += n, fp->out += n, fp->stored -= (uint32_t)n;
	}
	return 0;
}

static inline void mgz_copy16(uint8_t *dst, const uint8_t *src) // load 16 bytes, then store them; compiled to vector moves
{
	uint8_t t[16];
	memcpy(t, src, 16), memcpy(dst, t, 16);
}

// Decode a Huffman block; return 0 if finished, 1 if the output is full or <0 on error.
//
// The loop checks the space once per iteration and then decodes without further checks: an iteration
// reads <30 bytes of input and writes <MGZ_OPAD bytes of output. At the end of file, the input is
// padded with zeros and each iteration checks that the previous one did not decode beyond the file.
static MGZ_FORCE_INLINE int mgz_huff_impl(gzFile fp)
{
#define MGZ_REFILL() (bb |= mgz_le64(in) << bc, in += (63 - bc) >> 3, bc |= 56) // then bc>=56
#define MGZ_TAKE(e) (bb >>= (e) & 0xff, bc -= (e) & 0xff)
#define MGZ_EXTRA(e) ((uint32_t)((saved & ((1ull << ((e) & 0xff)) - 1)) >> ((e) >> 8 & 15)))
	const uint32_t *const lt = fp->ltab, *const dt = fp->dtab, lmask = (1u << MGZ_LBITS) - 1, dmask = (1u << MGZ_DBITS) - 1;
	const uint8_t *in = fp->in, *in_lim = fp->in_lim, *const hist = fp->hist, *src;
	uint8_t *out = fp->out, *out_ok = out, *const out_lim = fp->out_lim, *end;
	uint64_t bb = fp->bb, saved;
	uint32_t bc = fp->bc, e, len, dist;
	int ret;

	MGZ_REFILL();
	for (;;) { // here bc>=MGZ_LBITS
		if (MGZ_UNLIKELY(in > in_lim)) { // rare unless near the end of file
			fp->in = in, fp->bb = bb, fp->bc = bc;
			if (mgz_load(fp) < 0) { ret = MGZ_ERRNO; break; }
			in = fp->in, in_lim = fp->in_lim;
			if (fp->in_eof) {
				if (mgz_overrun(in, fp->in_end, bc)) { ret = MGZ_BUF_ERROR; break; }
				out_ok = out;
			}
		}
		if (MGZ_UNLIKELY(out > out_lim)) { ret = 1; break; }
		e = lt[bb & lmask];
		MGZ_REFILL(); // this doesn't change the lower bits used above, so it overlaps with the table lookup
		if (e & MGZ_LIT) { // up to two literals on the fast path
			MGZ_TAKE(e), *out++ = (uint8_t)(e >> 16);
			e = lt[bb & lmask];
			if (e & MGZ_LIT) {
				MGZ_TAKE(e), *out++ = (uint8_t)(e >> 16);
				e = lt[bb & lmask];
			}
		}
		saved = bb, MGZ_TAKE(e);
		if (e & MGZ_LIT) {
			*out++ = (uint8_t)(e >> 16);
			continue;
		}
		if (MGZ_UNLIKELY(e & MGZ_EXC)) { // end of block, a long code or an invalid code
			if (e & MGZ_EOB) { ret = 0; break; }
			if (!(e & MGZ_SUB)) { ret = MGZ_DATA_ERROR; break; }
			e = lt[(e >> 16) + (bb & ((1u << (e >> 8 & 15)) - 1))];
			saved = bb, MGZ_TAKE(e);
			if (e & MGZ_LIT) {
				*out++ = (uint8_t)(e >> 16);
				continue;
			}
			if (e & MGZ_EXC) { ret = e & MGZ_EOB ? 0 : MGZ_DATA_ERROR; break; }
		}
		*out = (uint8_t)(e >> 24), out += e >> 12 & 1; // the literal ahead of the match, if there is one
		len = (e >> 16 & 0xff) + 3 + MGZ_EXTRA(e);
		e = dt[bb & dmask]; // at least 14 bits are left at this point
		MGZ_REFILL();
		if (MGZ_UNLIKELY(e & MGZ_EXC)) {
			if (!(e & MGZ_SUB)) { ret = MGZ_DATA_ERROR; break; }
			MGZ_TAKE(e);
			e = dt[(e >> 16) + (bb & ((1u << (e >> 8 & 15)) - 1))];
			if (e & MGZ_EXC) { ret = MGZ_DATA_ERROR; break; }
		}
		saved = bb, MGZ_TAKE(e);
		dist = (e >> 16) + MGZ_EXTRA(e);
		if (MGZ_UNLIKELY(dist > (size_t)(out - hist))) { ret = MGZ_DATA_ERROR; break; }
		src = out - dist, end = out + len;
		if (dist >= 16) { // the common case; copy 32 bytes first as most matches are shorter than that
			mgz_copy16(out, src), mgz_copy16(out + 16, src + 16);
			if (MGZ_UNLIKELY(len > 32))
				for (out += 32, src += 32; out < end; out += 16, src += 16) mgz_copy16(out, src);
		} else if (dist >= 8) {
			for (; out < end; out += 8, src += 8) mgz_put64(out, mgz_le64(src));
		} else { // repeat a pattern of dist bytes, without reading back what was just written
			static const uint8_t step[8] = { 0, 8, 8, 6, 8, 5, 6, 7 }; // the largest multiple of dist up to 8
			uint64_t w = mgz_le64(src) & ((1ull << dist * 8) - 1);
			for (e = dist; e < 8; e <<= 1) w |= w << e * 8;
			for (; out < end; out += step[dist]) mgz_put64(out, w);
		}
		out = end;
	}
	if (fp->in_eof && mgz_overrun(in, fp->in_end, bc)) // drop what may have been decoded from the padding
		out = out_ok, ret = MGZ_BUF_ERROR;
	fp->in = in, fp->bb = bb, fp->bc = bc, fp->out = out;
	return ret;
}

#ifdef MGZ_BMI2
MGZ_BMI2 static int mgz_huff_bmi2(gzFile fp) { return mgz_huff_impl(fp); }
#endif

static int mgz_huff(gzFile fp)
{
#ifdef MGZ_BMI2
	if (fp->hw_bmi2) return mgz_huff_bmi2(fp);
#endif
	return mgz_huff_impl(fp);
}

// Decode until the output buffer is full or the gzip member ends
static int mgz_inflate(gzFile fp)
{
	uint8_t *start;
	int ret = 0;
	if (fp->out > fp->out_lim) { // the buffer is full and has been returned; keep the window only
		size_t k = fp->out - fp->hist < MGZ_WSIZE ? fp->out - fp->hist : MGZ_WSIZE;
		memmove(fp->obuf, fp->out - k, k);
		fp->hist = fp->obuf, fp->out = fp->obuf + k;
	}
	start = fp->out;
	while (fp->out <= fp->out_lim) {
		if (fp->btype == MGZ_B_NONE) {
			if (fp->last) break;
			if ((ret = mgz_block_head(fp)) < 0) break;
		}
		ret = fp->btype == MGZ_B_STORED ? mgz_stored(fp) : mgz_huff(fp);
		if (ret < 0) break;
		if (ret == 0) fp->btype = MGZ_B_NONE;
	}
	fp->rd = start, fp->rd_end = fp->out;
	fp->crc = mgz_crc32(fp, fp->crc, start, fp->out - start);
	fp->isize += (uint32_t)(fp->out - start);
	if (ret < 0) return ret;
	if (fp->btype == MGZ_B_NONE && fp->last) { // end of the deflate stream; check the gzip trailer
		fp->in -= fp->bc >> 3, fp->bb = 0, fp->bc = 0;
		if (mgz_need(fp, 8) < 0) return MGZ_BUF_ERROR;
		if (mgz_le32(fp->in) != fp->crc || mgz_le32(fp->in + 4) != fp->isize) return MGZ_DATA_ERROR;
		fp->in += 8, fp->mode = MGZ_LOOK;
	}
	return 0;
}

/************
 * File I/O *
 ************/

static int mgz_header(gzFile fp) // parse a gzip header
{
	int flag;
	if (mgz_need(fp, 10) < 0) return MGZ_BUF_ERROR;
	if (fp->in[2] != 8 || (fp->in[3] & 0xe0)) return MGZ_DATA_ERROR; // not deflate, or reserved flags set
	flag = fp->in[3], fp->in += 10;
	if (flag & 4) { // FEXTRA
		if (mgz_need(fp, 2) < 0) return MGZ_BUF_ERROR;
		fp->in += 2;
		if (mgz_skip(fp, fp->in[-2] | fp->in[-1] << 8) < 0) return MGZ_BUF_ERROR;
	}
	if ((flag & 8) && mgz_skip(fp, -1) < 0) return MGZ_BUF_ERROR; // FNAME
	if ((flag & 16) && mgz_skip(fp, -1) < 0) return MGZ_BUF_ERROR; // FCOMMENT
	if ((flag & 2) && mgz_skip(fp, 2) < 0) return MGZ_BUF_ERROR; // FHCRC; not verified
	fp->bb = 0, fp->bc = 0, fp->btype = MGZ_B_NONE, fp->last = 0, fp->crc = 0, fp->isize = 0;
	fp->out = fp->obuf, fp->hist = fp->obuf; // a member can't refer to data in the previous member
	fp->mode = MGZ_INFLATE, fp->seen_gz = 1;
	return 0;
}

static void mgz_fetch(gzFile fp) // get more data for gzread(); set fp->eof or fp->err if there is none
{
	int ret = 0;
	if (fp->mode == MGZ_LOOK) { // at the start of the file or right behind a gzip member
		size_t n;
		mgz_need(fp, 2);
		if (fp->err) return;
		n = fp->in_end - fp->in;
		if (n >= 2 && fp->in[0] == 0x1f && fp->in[1] == 0x8b) ret = mgz_header(fp);
		else if (n == 1 && fp->in[0] == 0x1f && fp->seen_gz) ret = MGZ_BUF_ERROR; // most likely a truncated header
		else if (n == 0 || fp->seen_gz) fp->eof = 1; // like zlib, ignore trailing garbage
		else fp->mode = MGZ_COPY; // not gzip'd
	}
	if (ret == 0 && fp->mode == MGZ_INFLATE) {
		ret = mgz_inflate(fp);
	} else if (fp->mode == MGZ_COPY) {
		if (mgz_need(fp, 1) < 0) fp->eof = 1;
		fp->rd = fp->in, fp->rd_end = fp->in = fp->in_end;
	}
	if (ret < 0 && fp->err == 0) fp->err = ret;
}

gzFile gzdopen(int fd, const char *mode)
{
	gzFile fp;
	uint8_t *buf;
	if (fd < 0 || mode == 0 || strchr(mode, 'r') == 0 || strpbrk(mode, "wa+") != 0) return 0;
	fp = (gzFile)malloc(sizeof(*fp) + MGZ_IPAD + MGZ_ISIZE + MGZ_IPAD + MGZ_WSIZE + MGZ_OSIZE + MGZ_OPAD);
	if (fp == 0) return 0;
	memset(fp, 0, sizeof(*fp));
	buf = (uint8_t*)(fp + 1);
	fp->fd = fd;
	fp->ibuf = buf + MGZ_IPAD; // MGZ_IPAD bytes ahead such that in_lim never points before the allocation
	fp->in = fp->in_end = fp->ibuf, fp->in_lim = fp->ibuf - MGZ_IPAD;
	fp->obuf = fp->ibuf + MGZ_ISIZE + MGZ_IPAD;
	fp->out = fp->obuf, fp->out_lim = fp->obuf + MGZ_WSIZE + MGZ_OSIZE, fp->hist = fp->obuf;
	fp->hw_crc = mgz_has_clmul();
#ifdef MGZ_BMI2
	fp->hw_bmi2 = __builtin_cpu_supports("bmi2") != 0;
#endif
	mgz_crc_init(fp);
	return fp;
}

gzFile gzopen(const char *path, const char *mode)
{
	gzFile fp;
	int fd;
	if (path == 0 || (fd = open(path, O_RDONLY)) < 0) return 0;
	if ((fp = gzdopen(fd, mode)) == 0) close(fd);
	return fp;
}

int gzread(gzFile fp, void *buf, unsigned len)
{
	unsigned n_read = 0;
	if (fp == 0 || (int)len < 0) return -1;
	while (n_read < len) {
		size_t n = fp->rd_end - fp->rd;
		if (n > 0) {
			n = n < len - n_read ? n : len - n_read;
			memcpy((uint8_t*)buf + n_read, fp->rd, n);
			fp->rd += n, n_read += (unsigned)n;
		} else if (fp->eof || fp->err) break;
		else mgz_fetch(fp);
	}
	return n_read > 0 ? (int)n_read : fp->err ? -1 : 0;
}

int gzclose(gzFile fp)
{
	int ret;
	if (fp == 0) return -2;
	ret = fp->err == MGZ_BUF_ERROR ? MGZ_BUF_ERROR : 0;
	if (close(fp->fd) < 0) ret = MGZ_ERRNO;
	free(fp);
	return ret;
}
