/*33:*/
#line 894 "phase1prune2.w"

#include "phase1prune2.h"
#include <iostream> 
using namespace std;
int main(int argc,char*argv[]){
phase1prune2::init();
int t[10000];
for(int i= 0;i<10000;i++)
t[i]= random_move();
kocsymm kc;
/*34:*/
#line 912 "phase1prune2.w"

for(int i= 0;i<10000;i++){
kc.move(t[i]);
int d= phase1prune2::lookup(kc);
for(int d2= d-1;d2<=d+2;d2++){
int nextmovemask= 0;
kocsymm kc2;
int dt= phase1prune2::lookup(kc,d2,nextmovemask);
if(dt!=d)
error("mismatch on lookup");
int bc= 0;
for(int mv= 0;mv<NMOVES;mv++){
kc2= kc;
kc2.move(mv);
dt= phase1prune2::lookup(kc2);
if(dt<d2)
bc|= (1<<mv);
}
if(nextmovemask!=bc)
error("! move mask error");
}
}

/*:34*/
#line 904 "phase1prune2.w"

/*35:*/
#line 937 "phase1prune2.w"

int sum= 0;
duration();
for(int i= 0;i<1;i++)
for(int j= 0;j<10000;j++){
kc.move(t[j]);
sum+= phase1prune2::lookup(kc);
}
cout<<"Did 100M basic lookups in "<<duration()<<" sum "<<sum<<endl;

/*:35*/
#line 905 "phase1prune2.w"

/*36:*/
#line 949 "phase1prune2.w"

int prev= 10;
int nextmovemask= 0;
for(int i= 0;i<1;i++)
for(int j= 0;j<10000;j++){
kc.move(t[j]);
int r= phase1prune2::lookup(kc,prev,nextmovemask);
sum+= r+nextmovemask;
prev= r;
}
cout<<"Did 100M extended lookups in "<<duration()<<" sum "<<sum<<endl;

/*:36*/
#line 906 "phase1prune2.w"

/*37:*/
#line 963 "phase1prune2.w"

for(int i= 0;i<1000;i++)
for(int j= 0;j<10000;j++){
kc.move(t[j]);
phase1prune2::solve(kc);
}
cout<<"Did 10M solves in "<<duration()<<" sum "<<sum<<endl;
for(int i= 0;i<1000;i++)
for(int j= 0;j<10000;j++){
kc.move(t[j]);
phase1prune2::solve2(kc);
}
cout<<"Did 10M solve2s in "<<duration()<<" sum "<<sum<<endl;/*:37*/
#line 907 "phase1prune2.w"

}

/*:33*/
