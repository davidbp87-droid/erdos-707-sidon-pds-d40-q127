/* Exhaustive embedding search: S={0,a,b,d} in affine image of Singer D.
   For each (set,q): try t=d0 in D, t+u*a=d1 in D; solve u*a=d1-d0 (mod v)
   completely (all classes, u a unit), test t+u*b, t+u*d in D.
   Output: q idx u t   with u=-1 if none. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int gcd(int a, int b){ while(b){ int t=a%b; a=b; b=t; } return a; }
static int egcd(int a, int b, int *x, int *y){
    if(!b){ *x=1; *y=0; return a; }
    int x1,y1; int g=egcd(b,a%b,&x1,&y1); *x=y1; *y=x1-y1*(a/b); return g;
}

int main(int argc, char **argv){
    FILE *in=fopen(argv[1],"r"), *out=fopen(argv[2],"w");
    if(!in||!out) return 1;
    int ns; if(fscanf(in,"%d",&ns)!=1) return 1;
    int *A=malloc(ns*sizeof(int)),*B=malloc(ns*sizeof(int)),*D=malloc(ns*sizeof(int));
    for(int i=0;i<ns;i++) if(fscanf(in,"%d %d %d",&A[i],&B[i],&D[i])!=3) return 1;
    int nq; if(fscanf(in,"%d",&nq)!=1) return 1;
    for(int qi=0;qi<nq;qi++){
        int q,nd; if(fscanf(in,"%d %d",&q,&nd)!=2) return 1;
        int v=q*q+q+1;
        int *ds=malloc(nd*sizeof(int));
        char *inD=calloc(v,1);
        for(int i=0;i<nd;i++){ if(fscanf(in,"%d",&ds[i])!=1) return 1; inD[ds[i]]=1; }
        for(int idx=0;idx<ns;idx++){
            int a=A[idx],b=B[idx],d=D[idx],found_u=-1,found_t=-1;
            if(a%v!=0 && b%v!=0 && d%v!=0 && a%v!=b%v && a%v!=d%v && b%v!=d%v){
                int g=gcd(a,v), step=v/g;
                int x,y; egcd(a/g,step,&x,&y);
                int ainv=((x%step)+step)%step; /* inverse of a/g mod v/g */
                for(int i0=0;i0<nd && found_u<0;i0++){
                    int t=ds[i0];
                    for(int i1=0;i1<nd;i1++){
                        int rhs=((ds[i1]-t)%v+v)%v;
                        if(rhs%g) continue;
                        int u0=(int)((long long)(rhs/g)*ainv%step);
                        for(int k=0;k<g;k++){
                            int u=u0+k*step;
                            if(gcd(u,v)!=1) continue;
                            if(inD[(t+(int)((long long)u*b%v))%v] &&
                               inD[(t+(int)((long long)u*d%v))%v]){
                                found_u=u; found_t=t; break;
                            }
                        }
                        if(found_u>=0) break;
                    }
                }
            }
            fprintf(out,"%d %d %d %d\n",q,idx,found_u,found_t);
        }
        free(ds); free(inD);
    }
    fclose(in); fclose(out);
    return 0;
}
