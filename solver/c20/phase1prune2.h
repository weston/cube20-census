/*1:*/
#line 69 "phase1prune2.w"

#ifndef PHASE1PRUNE2_H
#define PHASE1PRUNE2_H
#include "kocsymm.h"
/*6:*/
#line 157 "phase1prune2.w"

#ifdef HALF
const int BYTES_PER_ENTRY= 8;
#endif
#line 161 "phase1prune2.w"
#ifdef SLICE
const int BYTES_PER_ENTRY= 5;
#endif
#line 164 "phase1prune2.w"
#ifdef QUARTER
const int BYTES_PER_ENTRY= 4;
#endif
#line 167 "phase1prune2.w"

/*:6*//*29:*/
#line 764 "phase1prune2.w"

struct forceinfo{
int initstate;
unsigned int enc;
};

/*:29*/
#line 73 "phase1prune2.w"
;
class phase1prune2{
public:
static void init(int suppress_writing= 0);

/*8:*/
#line 182 "phase1prune2.w"

static void gen_table();
static int read_table();
static void write_table();
static void check_integrity();

/*:8*//*16:*/
#line 396 "phase1prune2.w"

static int lookup(const kocsymm&kc);
static int lookup(const kocsymm&kc,int togo,int&nextmovemask);
static int lookup(const kocsymm&kc,int togo,int&nextmovemask,
forceinfo&fi);
static moveseq solve(kocsymm kc);
static void solve2(kocsymm kc);

/*:16*//*30:*/
#line 772 "phase1prune2.w"

static int calculate_forced(kocsymm kc,forceinfo&fi);

/*:30*/
#line 78 "phase1prune2.w"

/*3:*/
#line 111 "phase1prune2.w"

static unsigned int memsize;
static unsigned char*mem;
static int file_checksum;
static const char*const filename;

/*:3*//*24:*/
#line 681 "phase1prune2.w"

static short extract_moves[KOCSYMM*NMOVES][16];
static char forced_movemove[NMOVES][NMOVES];
static char forced_single[EDGEPERM];

/*:24*/
#line 79 "phase1prune2.w"

};
#endif
#line 82 "phase1prune2.w"

/*:1*/
