#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
typedef struct {int n,m; int *id; double *s;} handle_t;
static handle_t hs[8]; static int nh=0;
void fgslib_gs_setup_(int *h, int64_t *labels, int *n,int *comm,int *np) {
 assert(*np==1 && nh<8); handle_t *a=&hs[nh]; *h=++nh;
 a->n=*n; a->m=0; a->id=malloc(*n*sizeof(int));
 for(int i=0;i<*n;i++){assert(labels[i]>0 && labels[i]<10000000);a->id[i]=(int)labels[i];if(a->id[i]>a->m)a->m=a->id[i];}
 a->s=calloc(a->m+1,sizeof(double));
}
void fgslib_gs_op_(int*h,double*v,int*dom,int*op,int*tr) {
 handle_t*a=&hs[*h-1]; assert(*dom==1 && *op==1 && *tr==0);
 memset(a->s,0,(a->m+1)*sizeof(double));
 for(int i=0;i<a->n;i++)a->s[a->id[i]]+=v[i];
 for(int i=0;i<a->n;i++)v[i]=a->s[a->id[i]];
}
