CC=gcc
CFLAGS=-g -Wall -O2 -Wno-unused-function -Wno-format
BINDIR=/usr/local/bin

all:seqtk

seqtk:seqtk.c khash.h kseq.h minigz.h minigz.c
		$(CC) $(CFLAGS) seqtk.c minigz.c -o $@ -lm

install:all
		install seqtk $(BINDIR)

clean:
		rm -fr gmon.out *.o ext/*.o a.out seqtk trimadap *~ *.a *.dSYM session*
