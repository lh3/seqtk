/* minigz: a small, fast, read-only replacement for zlib's gzFile API.
 *
 * Only gzopen(), gzdopen(), gzread() and gzclose() are provided. They are
 * declared exactly as in zlib.h, so code like KSEQ_INIT(gzFile, gzread) works
 * unchanged. As the names clash with zlib's, do not link both into a program.
 *
 * There is no global state: different files can be read in different threads.
 * An open file takes about 200kb of memory.
 */
#ifndef MINIGZ_H
#define MINIGZ_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct gzFile_s *gzFile;

/* Open a file, or take over an open file descriptor, for reading. `mode` must
 * contain 'r'. Return NULL on failure.
 *
 * As with zlib, input that does not start with a gzip header is read as is,
 * concatenated gzip members (e.g. BGZF) are decoded as one stream, and anything
 * after the last member that is not a gzip header is ignored. */
gzFile gzopen(const char *path, const char *mode);
gzFile gzdopen(int fd, const char *mode);

/* Read up to `len` uncompressed bytes into `buf`. Return the number of bytes
 * read, 0 at the end of file, or -1 on error.
 *
 * Unlike zlib, a gzip stream that ends prematurely is an error: gzread()
 * returns the data decoded so far and then -1, rather than 0. */
int gzread(gzFile fp, void *buf, unsigned len);

/* Close the file and free memory. Return 0 on success, -5 (Z_BUF_ERROR) if the
 * gzip stream was truncated, -1 (Z_ERRNO) if close() failed or -2
 * (Z_STREAM_ERROR) if `fp` is NULL. */
int gzclose(gzFile fp);

#ifdef __cplusplus
}
#endif

#endif
