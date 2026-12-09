/*1:*/
#line 69 "phase1prune.w"

#ifndef PHASE1PRUNE_H
#define PHASE1PRUNE_H
#include "kocsymm.h"
/*6:*/
#line 150 "phase1prune.w"

#ifdef HALF
const int BYTES_PER_ENTRY= 4;
#endif
#line 154 "phase1prune.w"
#ifdef SLICE
const int BYTES_PER_ENTRY= 5;
#endif
#line 157 "phase1prune.w"
#ifdef QUARTER
const int BYTES_PER_ENTRY= 4;
#endif
#line 160 "phase1prune.w"

/*:6*/
#line 73 "phase1prune.w"
;
class phase1prune{
public:
static void init(int suppress_writing= 0);
static int lookup(const kocsymm&kc,int&mask);
/*8:*/
#line 175 "phase1prune.w"

static void gen_table();
static int read_table();
static void write_table();
static void check_integrity();

/*:8*//*16:*/
#line 390 "phase1prune.w"

static int lookup(const kocsymm&kc);
static int lookup(const kocsymm&kc,int togo,int&nextmovemask);
static moveseq solve(kocsymm kc);

/*:16*/
#line 78 "phase1prune.w"

/*3:*/
#line 106 "phase1prune.w"

static unsigned int memsize;
static unsigned char*mem;
static int file_checksum;
static const char*const filename;

/*:3*/
#line 79 "phase1prune.w"

};
#endif
#line 82 "phase1prune.w"

/*:1*/
