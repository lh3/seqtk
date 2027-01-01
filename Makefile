CC=gcc
CFLAGS=-g -Wall -O3 -Wno-unused-function -Wno-format
BINDIR=$(PREFIX)/bin

all:seqtk

seqtk:seqtk.c khash.h kseq.h minigz.h minigz.c
		$(CC) $(CFLAGS) seqtk.c minigz.c -o $@ $(LDFLAGS) -lm

install:all
		install -v -m 0755 seqtk $(BINDIR)

clean:
		rm -fr gmon.out *.o ext/*.o a.out seqtk trimadap *~ *.a *.dSYM session*
