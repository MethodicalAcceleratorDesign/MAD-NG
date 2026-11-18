/* GTPSA regression tests: mixed orders, aliasing, indexing and complex branches. */
#include "mad_tpsa_impl.h"
#include "mad_ctpsa_impl.h"
#include <stdio.h>
#include <stdlib.h>
static int checks;
#define CHECK(x) do { ++checks; if (!(x)) { fprintf(stderr,"FAIL %s:%d: %s\n",__FILE__,__LINE__,#x); exit(1); } } while (0)
static void mad_tpsa_checks(void)
{
  const desc_t *d = mad_desc_newv(1,8);
  void (*dual[])(const tpsa_t*,tpsa_t*,tpsa_t*) = { mad_tpsa_sincos, mad_tpsa_sincosh,
    mad_tpsa_sincosq, mad_tpsa_sincosmq, mad_tpsa_sincoshq, mad_tpsa_sincoshmq };
  for (int f=0; f<6; ++f) for (int sm=0; sm<=6; ++sm)
    for (int cm=0; cm<=6; ++cm) for (int alias=0; alias<3; ++alias) {
      tpsa_t *a=mad_tpsa_newd(d,alias==1?sm:alias==2?cm:6);
      tpsa_t *s=alias==1?a:mad_tpsa_newd(d,sm), *c=alias==2?a:mad_tpsa_newd(d,cm);
      tpsa_t *rs=mad_tpsa_newd(d,6), *rc=mad_tpsa_newd(d,6);
      if (mad_tpsa_ord(a,0)) mad_tpsa_setvar(a,.2,1,1);
      else mad_tpsa_setval(a,.2);
      dual[f](a,rs,rc); dual[f](a,s,c);
      for (int i=0; i<=sm; ++i) CHECK(fabs(mad_tpsa_geti(s,i)-mad_tpsa_geti(rs,i)) < 1e-12);
      for (int i=0; i<=cm; ++i) CHECK(fabs(mad_tpsa_geti(c,i)-mad_tpsa_geti(rc,i)) < 1e-12);
      if(s!=a) mad_tpsa_del(s); if(c!=a) mad_tpsa_del(c);
      mad_tpsa_del(a); mad_tpsa_del(rs); mad_tpsa_del(rc);
    }
  tpsa_t *a=mad_tpsa_newd(d,8), *b=mad_tpsa_newd(d,8), *c=mad_tpsa_newd(d,8);
  mad_tpsa_setvar(a,8,1,1); mad_tpsa_mo(c,1); mad_tpsa_wf(a,c);
  CHECK(isfinite(fabs(mad_tpsa_geti(c,1))));
  mad_tpsa_setval(a,8); mad_tpsa_erfc(a,c);
  CHECK(fabs(mad_tpsa_geti(c,0)/erfc(8)-1)<1e-14);
  for(int dst=0;dst<=5;++dst)for(int src=0;src<=5;++src)
    for(int n=1;n<=6-MAX(dst,src);++n) {
      mad_tpsa_mo(a,8); mad_tpsa_setval(a,5); mad_tpsa_seti(a,3,0,2);
      num_t ref[8]; mad_tpsa_getv(a,src,n,ref); mad_tpsa_getv(a,src,n,a->coef+dst);
      for(int i=0;i<n;++i) CHECK(a->coef[dst+i]==ref[i]);
    }
  mad_tpsa_mo(a,2); mad_tpsa_setvar(a,0,1,1); mad_tpsa_seti(a,2,0,1);
  mad_tpsa_mo(c,4); const tpsa_t *ma[]={a}; tpsa_t *mc[]={c};
  mad_tpsa_pminv(1,ma,1,mc,(idx_t[]){1}); CHECK(fabs(mad_tpsa_geti(c,3)-2)<1e-14);
  mad_tpsa_del(a); mad_tpsa_del(b); mad_tpsa_del(c); mad_desc_del(d);
  d=mad_desc_newv(2,4);
  a=mad_tpsa_newd(d,4);b=mad_tpsa_newd(d,4);c=mad_tpsa_newd(d,4);
  tpsa_t *e=mad_tpsa_newd(d,4);
  mad_tpsa_setvar(a,0,1,1);mad_tpsa_setvar(b,0,2,1);
  const tpsa_t *map[]={a,b};tpsa_t *out[]={b,a};
  mad_tpsa_setvar(c,0,1,1);mad_tpsa_setvar(e,0,2,1);const tpsa_t *id[]={c,e};
  mad_tpsa_compose(2,map,2,id,out);
  CHECK(mad_tpsa_geti(b,1)==1 && mad_tpsa_geti(a,2)==1);
  mad_tpsa_setvar(a,0,1,1);mad_tpsa_setvar(b,0,2,1);
  mad_tpsa_mconv(2,map,2,out,0,NULL,0);
  CHECK(mad_tpsa_geti(b,1)==1 && mad_tpsa_geti(a,2)==1);
  mad_tpsa_setvar(a,0,1,1);mad_tpsa_setvar(b,0,2,1);
  const tpsa_t *field[]={b};mad_tpsa_fgrad(1,field,a,a);CHECK(mad_tpsa_geti(a,2)==1);
  mad_tpsa_setvar(a,0,1,1);mad_tpsa_setvar(b,0,2,1);
  mad_tpsa_fld2vec(2,map,c);mad_tpsa_fld2vec(2,map,a);CHECK(mad_tpsa_equ(a,c,1e-14));
  mad_tpsa_setvar(a,0,1,1);mad_tpsa_setvar(b,0,2,1);mad_tpsa_mul(a,b,a);
  tpsa_t *refout[]={c,e}, *aliasout[]={a,b};
  mad_tpsa_vec2fld(2,a,refout);mad_tpsa_vec2fld(2,a,aliasout);
  CHECK(mad_tpsa_equ(a,c,1e-14) && mad_tpsa_equ(b,e,1e-14));
  mad_tpsa_setvar(a,0,1,1);mad_tpsa_setvar(b,0,2,1);
  mad_tpsa_setm(a,2,(ord_t[]){0,2},0,1);mad_tpsa_setm(b,2,(ord_t[]){2,0},0,1);
  mad_tpsa_mo(c,1);mad_tpsa_minv(2,map,2,refout);
  CHECK(fabs(mad_tpsa_getm(e,2,(ord_t[]){1,2})-2)<1e-14);
  mad_tpsa_setval(a,0);mad_tpsa_setval(b,0);const tpsa_t *in[]={c};tpsa_t *res[]={e};
  mad_tpsa_exppb(2,map,1,in,res);CHECK(mad_tpsa_equ(c,e,1e-14));
  mad_tpsa_del(a);mad_tpsa_del(b);mad_tpsa_del(c);mad_tpsa_del(e);mad_desc_del(d);
}
static void mad_ctpsa_checks(void)
{
  const desc_t *d = mad_desc_newv(1,8);
  void (*dual[])(const ctpsa_t*,ctpsa_t*,ctpsa_t*) = { mad_ctpsa_sincos, mad_ctpsa_sincosh,
    mad_ctpsa_sincosq, mad_ctpsa_sincosmq, mad_ctpsa_sincoshq, mad_ctpsa_sincoshmq };
  for (int f=0; f<6; ++f) for (int sm=0; sm<=6; ++sm)
    for (int cm=0; cm<=6; ++cm) for (int alias=0; alias<3; ++alias) {
      ctpsa_t *a=mad_ctpsa_newd(d,alias==1?sm:alias==2?cm:6);
      ctpsa_t *s=alias==1?a:mad_ctpsa_newd(d,sm), *c=alias==2?a:mad_ctpsa_newd(d,cm);
      ctpsa_t *rs=mad_ctpsa_newd(d,6), *rc=mad_ctpsa_newd(d,6);
      if (mad_ctpsa_ord(a,0)) mad_ctpsa_setvar(a,(.2+.1*I),1,1);
      else mad_ctpsa_setval(a,(.2+.1*I));
      dual[f](a,rs,rc); dual[f](a,s,c);
      for (int i=0; i<=sm; ++i) CHECK(cabs(mad_ctpsa_geti(s,i)-mad_ctpsa_geti(rs,i)) < 1e-12);
      for (int i=0; i<=cm; ++i) CHECK(cabs(mad_ctpsa_geti(c,i)-mad_ctpsa_geti(rc,i)) < 1e-12);
      if(s!=a) mad_ctpsa_del(s); if(c!=a) mad_ctpsa_del(c);
      mad_ctpsa_del(a); mad_ctpsa_del(rs); mad_ctpsa_del(rc);
    }
  ctpsa_t *a=mad_ctpsa_newd(d,8), *b=mad_ctpsa_newd(d,8), *c=mad_ctpsa_newd(d,8);
  mad_ctpsa_setvar(a,8,1,1); mad_ctpsa_mo(c,1); mad_ctpsa_wf(a,c);
  CHECK(isfinite(cabs(mad_ctpsa_geti(c,1))));
  mad_ctpsa_setval(a,8); mad_ctpsa_erfc(a,c);
  CHECK(cabs(mad_ctpsa_geti(c,0)/erfc(8)-1)<1e-14);
  for(int dst=0;dst<=5;++dst)for(int src=0;src<=5;++src)
    for(int n=1;n<=6-MAX(dst,src);++n) {
      mad_ctpsa_mo(a,8); mad_ctpsa_setval(a,5); mad_ctpsa_seti(a,3,0,2);
      cpx_t ref[8]; mad_ctpsa_getv(a,src,n,ref); mad_ctpsa_getv(a,src,n,a->coef+dst);
      for(int i=0;i<n;++i) CHECK(a->coef[dst+i]==ref[i]);
    }
  mad_ctpsa_mo(a,2); mad_ctpsa_setvar(a,0,1,1); mad_ctpsa_seti(a,2,0,1);
  mad_ctpsa_mo(c,4); const ctpsa_t *ma[]={a}; ctpsa_t *mc[]={c};
  mad_ctpsa_pminv(1,ma,1,mc,(idx_t[]){1}); CHECK(cabs(mad_ctpsa_geti(c,3)-2)<1e-14);
  mad_ctpsa_del(a); mad_ctpsa_del(b); mad_ctpsa_del(c); mad_desc_del(d);
  d=mad_desc_newv(2,4);
  a=mad_ctpsa_newd(d,4);b=mad_ctpsa_newd(d,4);c=mad_ctpsa_newd(d,4);
  ctpsa_t *e=mad_ctpsa_newd(d,4);
  mad_ctpsa_setvar(a,0,1,1);mad_ctpsa_setvar(b,0,2,1);
  const ctpsa_t *map[]={a,b};ctpsa_t *out[]={b,a};
  mad_ctpsa_setvar(c,0,1,1);mad_ctpsa_setvar(e,0,2,1);const ctpsa_t *id[]={c,e};
  mad_ctpsa_compose(2,map,2,id,out);
  CHECK(mad_ctpsa_geti(b,1)==1 && mad_ctpsa_geti(a,2)==1);
  mad_ctpsa_setvar(a,0,1,1);mad_ctpsa_setvar(b,0,2,1);
  mad_ctpsa_mconv(2,map,2,out,0,NULL,0);
  CHECK(mad_ctpsa_geti(b,1)==1 && mad_ctpsa_geti(a,2)==1);
  mad_ctpsa_setvar(a,0,1,1);mad_ctpsa_setvar(b,0,2,1);
  const ctpsa_t *field[]={b};mad_ctpsa_fgrad(1,field,a,a);CHECK(mad_ctpsa_geti(a,2)==1);
  mad_ctpsa_setvar(a,0,1,1);mad_ctpsa_setvar(b,0,2,1);
  mad_ctpsa_fld2vec(2,map,c);mad_ctpsa_fld2vec(2,map,a);CHECK(mad_ctpsa_equ(a,c,1e-14));
  mad_ctpsa_setvar(a,0,1,1);mad_ctpsa_setvar(b,0,2,1);mad_ctpsa_mul(a,b,a);
  ctpsa_t *refout[]={c,e}, *aliasout[]={a,b};
  mad_ctpsa_vec2fld(2,a,refout);mad_ctpsa_vec2fld(2,a,aliasout);
  CHECK(mad_ctpsa_equ(a,c,1e-14) && mad_ctpsa_equ(b,e,1e-14));
  mad_ctpsa_setvar(a,0,1,1);mad_ctpsa_setvar(b,0,2,1);
  mad_ctpsa_setm(a,2,(ord_t[]){0,2},0,1);mad_ctpsa_setm(b,2,(ord_t[]){2,0},0,1);
  mad_ctpsa_mo(c,1);mad_ctpsa_minv(2,map,2,refout);
  CHECK(cabs(mad_ctpsa_getm(e,2,(ord_t[]){1,2})-2)<1e-14);
  mad_ctpsa_setval(a,0);mad_ctpsa_setval(b,0);const ctpsa_t *in[]={c};ctpsa_t *res[]={e};
  mad_ctpsa_exppb(2,map,1,in,res);CHECK(mad_ctpsa_equ(c,e,1e-14));
  mad_ctpsa_del(a);mad_ctpsa_del(b);mad_ctpsa_del(c);mad_ctpsa_del(e);mad_desc_del(d);
}

static void io_checks(void)
{
  for (int np=0; np<=2; np+=2) for (int limits=0; limits<=1; ++limits) {
    const ord_t no[] = {2,3,1,2};
    const desc_t *d = mad_desc_newvpo(2,3,np,np,0,0,limits ? no : NULL);
    tpsa_t *a = mad_tpsa_newd(d,3);
    ctpsa_t *z = mad_ctpsa_newd(d,3);
    int n = mad_desc_maxlen(d,3);
    for (int i=0; i<n; ++i) {
      mad_tpsa_seti(a,i,0,i+.25);
      mad_ctpsa_seti(z,i,0,i+.25+(i-.5)*I);
    }
    FILE *fp = tmpfile(); CHECK(fp);
    mad_tpsa_print(a,"roundtrip",0,0,fp); rewind(fp);
    tpsa_t *b = mad_tpsa_scan(fp); CHECK(b && mad_tpsa_equ(a,b,1e-13));
    fclose(fp); mad_tpsa_del(b);
    fp = tmpfile(); CHECK(fp);
    mad_ctpsa_print(z,"roundtrip",0,0,fp); rewind(fp);
    ctpsa_t *w = mad_ctpsa_scan(fp); CHECK(w && mad_ctpsa_equ(z,w,1e-13));
    fclose(fp); mad_ctpsa_del(w);
    mad_tpsa_del(a); mad_ctpsa_del(z); mad_desc_del(d);
  }
}

static void mad_tpsa_logpb_checks(void)
{
  const desc_t *d = mad_desc_newv(2,6);
  const int orders[] = {0,1,3,6};
  for (int k=2; k<=5; ++k) for (int si=0; si<4; ++si)
    for (int ci=0; ci<4; ++ci) for (int alias=0; alias<4; ++alias) {
      int sm=orders[si], cm=orders[ci];
      if ((!sm && !cm) || (alias==2 && (sm!=6 || cm!=6))) continue;
      tpsa_t *f[2], *m[2], *guess[2], *out[2], *ref[2], *id[2];
      for (int i=0; i<2; ++i) {
        f[i]=mad_tpsa_newd(d,6); m[i]=mad_tpsa_newd(d,6);
        guess[i]=mad_tpsa_newd(d,6); id[i]=mad_tpsa_newd(d,6);
        ref[i]=mad_tpsa_newd(d,i?cm:sm);
        mad_tpsa_setvar(id[i],0,i+1,1);
      }
      mad_tpsa_setm(f[0],2,(ord_t[]){0,k},0,.1);
      mad_tpsa_setm(f[1],2,(ord_t[]){k,0},0,.08);
      const tpsa_t *field[]={f[0],f[1]}, *identity[]={id[0],id[1]};
      mad_tpsa_exppb(2,field,2,identity,m);
      for (int i=0; i<2; ++i) {
        mad_tpsa_scl(f[i],.7,guess[i]);
        out[i] = alias==2 ? m[1-i] : alias==3 ? guess[1-i]
                 : mad_tpsa_newd(d,i?cm:sm);
        mad_tpsa_mo(out[i],i?cm:sm);
      }
      const tpsa_t *map[]={m[0],m[1]}, *initial[]={guess[0],guess[1]};
      mad_tpsa_logpb(2,map,alias&1 ? initial : NULL,ref);
      mad_tpsa_logpb(2,map,alias&1 ? initial : NULL,out);
      for (int i=0; i<2; ++i) {
        CHECK(mad_tpsa_equ(out[i],ref[i],1e-12));
        for (int j=0; j<mad_desc_maxlen(d,i?cm:sm); ++j)
          CHECK(fabs(mad_tpsa_geti(out[i],j)-mad_tpsa_geti(f[i],j))<1e-12);
      }
      for (int i=0; i<2; ++i) {
        if (alias<2) mad_tpsa_del(out[i]);
        mad_tpsa_del(f[i]); mad_tpsa_del(m[i]); mad_tpsa_del(guess[i]);
        mad_tpsa_del(ref[i]); mad_tpsa_del(id[i]);
      }
    }
  mad_desc_del(d);
}

static void mad_ctpsa_logpb_checks(void)
{
  const desc_t *d = mad_desc_newv(2,6);
  const int orders[] = {0,1,3,6};
  for (int k=2; k<=5; ++k) for (int si=0; si<4; ++si)
    for (int ci=0; ci<4; ++ci) for (int alias=0; alias<4; ++alias) {
      int sm=orders[si], cm=orders[ci];
      if ((!sm && !cm) || (alias==2 && (sm!=6 || cm!=6))) continue;
      ctpsa_t *f[2], *m[2], *guess[2], *out[2], *ref[2], *id[2];
      for (int i=0; i<2; ++i) {
        f[i]=mad_ctpsa_newd(d,6); m[i]=mad_ctpsa_newd(d,6);
        guess[i]=mad_ctpsa_newd(d,6); id[i]=mad_ctpsa_newd(d,6);
        ref[i]=mad_ctpsa_newd(d,i?cm:sm);
        mad_ctpsa_setvar(id[i],0,i+1,1);
      }
      mad_ctpsa_setm(f[0],2,(ord_t[]){0,k},0,(.1+.03*I));
      mad_ctpsa_setm(f[1],2,(ord_t[]){k,0},0,(.08-.02*I));
      const ctpsa_t *field[]={f[0],f[1]}, *identity[]={id[0],id[1]};
      mad_ctpsa_exppb(2,field,2,identity,m);
      for (int i=0; i<2; ++i) {
        mad_ctpsa_scl(f[i],.7,guess[i]);
        out[i] = alias==2 ? m[1-i] : alias==3 ? guess[1-i]
                 : mad_ctpsa_newd(d,i?cm:sm);
        mad_ctpsa_mo(out[i],i?cm:sm);
      }
      const ctpsa_t *map[]={m[0],m[1]}, *initial[]={guess[0],guess[1]};
      mad_ctpsa_logpb(2,map,alias&1 ? initial : NULL,ref);
      mad_ctpsa_logpb(2,map,alias&1 ? initial : NULL,out);
      for (int i=0; i<2; ++i) {
        CHECK(mad_ctpsa_equ(out[i],ref[i],1e-12));
        for (int j=0; j<mad_desc_maxlen(d,i?cm:sm); ++j)
          CHECK(cabs(mad_ctpsa_geti(out[i],j)-mad_ctpsa_geti(f[i],j))<1e-12);
      }
      for (int i=0; i<2; ++i) {
        if (alias<2) mad_ctpsa_del(out[i]);
        mad_ctpsa_del(f[i]); mad_ctpsa_del(m[i]); mad_ctpsa_del(guess[i]);
        mad_ctpsa_del(ref[i]); mad_ctpsa_del(id[i]);
      }
    }
  mad_desc_del(d);
}

static void mad_tpsa_review_checks(void)
{
  const desc_t *d=mad_desc_newvp(1,3,1,1,0,0);
  tpsa_t *a=mad_tpsa_newd(d,3), *p=mad_tpsa_newd(d,3),
           *r=mad_tpsa_newd(d,3), *rp=mad_tpsa_newd(d,1);
  mad_tpsa_setvar(a,0,1,1); mad_tpsa_seti(a,2,0,1); mad_tpsa_seti(p,2,0,1);
  const tpsa_t *in[]={a,p}; tpsa_t *out[]={r,rp}, *alias[]={p,rp};
  mad_tpsa_translate(1,in,1,(num_t[]){0},out);
  CHECK(mad_tpsa_equ(a,r,0));
  mad_tpsa_translate(1,in,1,(num_t[]){.25},out);
  CHECK(mad_tpsa_geti(r,0)==.25 && mad_tpsa_geti(r,1)==1 && mad_tpsa_geti(r,2)==1);
  mad_tpsa_setm(a,2,(ord_t[]){2,0},0,1); mad_tpsa_setprm(rp,0,1);
  mad_tpsa_minv(2,in,1,out); mad_tpsa_minv(2,in,1,alias);
  CHECK(mad_tpsa_equ(r,p,1e-14));
  CHECK(fabs(mad_tpsa_getm(p,2,(ord_t[]){1,1})-2)<1e-14);
  mad_tpsa_del(a); mad_tpsa_del(p); mad_tpsa_del(r); mad_tpsa_del(rp); mad_desc_del(d);

  d=mad_desc_newv(1,170); a=mad_tpsa_newd(d,170); r=mad_tpsa_newd(d,170);
  mad_tpsa_setvar(a,.2,1,1); mad_tpsa_asinc(a,r);
  for(int i=0;i<=170;++i) CHECK(isfinite(fabs(mad_tpsa_geti(r,i))));
  CHECK(fabs(mad_tpsa_geti(r,170)/4776617635546.209-1)<1e-12);
  mad_tpsa_asinhc(a,r);
  for(int i=0;i<=170;++i) CHECK(isfinite(fabs(mad_tpsa_geti(r,i))));
  CHECK(fabs(mad_tpsa_geti(r,170)/5.870215868453111e-6-1)<1e-12);
  mad_tpsa_setvar(a,2,1,1); mad_tpsa_acosh(a,r);
  for(int i=0;i<=170;++i) CHECK(isfinite(fabs(mad_tpsa_geti(r,i))));
  CHECK(fabs(mad_tpsa_geti(r,0)-acosh(2))<1e-14);
  // Check (x*x-1) f'' + x f' = 0, including the manual/recurrence boundary.
  for(int n=0;n<169;++n) {
    num_t u=3.*(n+2)*(n+1)*mad_tpsa_geti(r,n+2),
          v=2.*(n+1)*(2*n+1)*mad_tpsa_geti(r,n+1), w=n*n*mad_tpsa_geti(r,n);
    CHECK(fabs(u+v+w)<1e-12*(fabs(u)+fabs(v)+fabs(w)));
  }
  mad_tpsa_del(a); mad_tpsa_del(r); mad_desc_del(d);
}

static void mad_ctpsa_review_checks(void)
{
  const desc_t *d=mad_desc_newvp(1,3,1,1,0,0);
  ctpsa_t *a=mad_ctpsa_newd(d,3), *p=mad_ctpsa_newd(d,3),
           *r=mad_ctpsa_newd(d,3), *rp=mad_ctpsa_newd(d,1);
  mad_ctpsa_setvar(a,0,1,1); mad_ctpsa_seti(a,2,0,1); mad_ctpsa_seti(p,2,0,1);
  const ctpsa_t *in[]={a,p}; ctpsa_t *out[]={r,rp}, *alias[]={p,rp};
  mad_ctpsa_translate(1,in,1,(cpx_t[]){0},out);
  CHECK(mad_ctpsa_equ(a,r,0));
  mad_ctpsa_translate(1,in,1,(cpx_t[]){.25},out);
  CHECK(mad_ctpsa_geti(r,0)==.25 && mad_ctpsa_geti(r,1)==1 && mad_ctpsa_geti(r,2)==1);
  mad_ctpsa_setm(a,2,(ord_t[]){2,0},0,1); mad_ctpsa_setprm(rp,0,1);
  mad_ctpsa_minv(2,in,1,out); mad_ctpsa_minv(2,in,1,alias);
  CHECK(mad_ctpsa_equ(r,p,1e-14));
  CHECK(cabs(mad_ctpsa_getm(p,2,(ord_t[]){1,1})-2)<1e-14);
  mad_ctpsa_del(a); mad_ctpsa_del(p); mad_ctpsa_del(r); mad_ctpsa_del(rp); mad_desc_del(d);

  d=mad_desc_newv(1,170); a=mad_ctpsa_newd(d,170); r=mad_ctpsa_newd(d,170);
  mad_ctpsa_setvar(a,.2,1,1); mad_ctpsa_asinc(a,r);
  for(int i=0;i<=170;++i) CHECK(isfinite(cabs(mad_ctpsa_geti(r,i))));
  CHECK(cabs(mad_ctpsa_geti(r,170)/4776617635546.209-1)<1e-12);
  mad_ctpsa_asinhc(a,r);
  for(int i=0;i<=170;++i) CHECK(isfinite(cabs(mad_ctpsa_geti(r,i))));
  CHECK(cabs(mad_ctpsa_geti(r,170)/5.870215868453111e-6-1)<1e-12);
  mad_ctpsa_setvar(a,2,1,1); mad_ctpsa_acosh(a,r);
  for(int i=0;i<=170;++i) CHECK(isfinite(cabs(mad_ctpsa_geti(r,i))));
  CHECK(cabs(mad_ctpsa_geti(r,0)-acosh(2))<1e-14);
  // Check (x*x-1) f'' + x f' = 0, including the manual/recurrence boundary.
  for(int n=0;n<169;++n) {
    cpx_t u=3.*(n+2)*(n+1)*mad_ctpsa_geti(r,n+2),
          v=2.*(n+1)*(2*n+1)*mad_ctpsa_geti(r,n+1), w=n*n*mad_ctpsa_geti(r,n);
    CHECK(cabs(u+v+w)<1e-12*(cabs(u)+cabs(v)+cabs(w)));
  }
  mad_ctpsa_del(a); mad_ctpsa_del(r); mad_desc_del(d);
}

static void complex_wrapper_checks(void)
{
  const desc_t *d=mad_desc_newv(1,6);
  ctpsa_t *a=mad_ctpsa_newd(d,6), *r=mad_ctpsa_newd(d,6);
  cpx_t z=8+8*I, v, c[5]; ord_t m[]={0}; idx_t sm[]={0};
  mad_ctpsa_setvar(a,z,1,1); mad_ctpsa_wf(a,r);
  c[0]=mad_ctpsa_geti(r,0); c[1]=-2*z*c[0]+I*M_2_SQRTPI;
  for(int n=1;n<4;++n) c[n+1]=-2*(z*c[n]+c[n-1])/(n+1);
  for(int n=3;n<5;++n) CHECK(cabs(mad_ctpsa_geti(r,n)/c[n]-1)<1e-6);
  mad_ctpsa_setm_r(a,0,m,0,0,3,2); mad_ctpsa_getm_r(a,0,m,&v); CHECK(v==3+2*I);
  mad_ctpsa_setsm_r(a,0,sm,0,0,4,1); mad_ctpsa_getsm_r(a,0,sm,&v); CHECK(v==4+I);
  mad_ctpsa_del(a); mad_ctpsa_del(r); mad_desc_del(d);
}

// Independent Decimal references, including the Gaussian part on the real axis.
static void wf_high_order_checks(void)
{
  const desc_t *d=mad_desc_newv(1,170);
  tpsa_t *a=mad_tpsa_newd(d,170), *r=mad_tpsa_newd(d,170);
  ctpsa_t *z=mad_ctpsa_newd(d,170), *w=mad_ctpsa_newd(d,170);
  const int orders[]={14,40,100,170};
  const cpx_t c40=1.2352076769674244e-36 + 2.1390820534312637e-36*I;
  const cpx_t c170=6.3743138897905010e-147 - 7.4284787810549726e-147*I;
  for(int j=0;j<4;++j) {
    int n=orders[j]; mad_ctpsa_mo(w,n); mad_ctpsa_setvar(z,9,1,1);
    mad_ctpsa_wf(z,w);
    if(n>=40) CHECK(cabs(mad_ctpsa_geti(w,40)/c40-1)<1e-12);
    if(n==170) CHECK(cabs(mad_ctpsa_geti(w,170)/c170-1)<1e-12);
    mad_ctpsa_mo(z,n); mad_ctpsa_wf(z,z);
    for(int k=0;k<=n;++k) CHECK(cabs(mad_ctpsa_geti(z,k)-mad_ctpsa_geti(w,k)) <= 1e-13*cabs(mad_ctpsa_geti(w,k)));
    mad_ctpsa_mo(z,170);
  }
  mad_tpsa_setvar(a,100,1,1); mad_tpsa_wf(a,r);
  for(int k=0;k<=170;++k) CHECK(mad_tpsa_geti(r,k)==0);
  mad_tpsa_setvar(a,28,1,1); mad_tpsa_wf(a,r);
  CHECK(mad_tpsa_geti(r,0)==0);
  CHECK(fabs(mad_tpsa_geti(r,50)-1.2276987826944551e-318)<=2*0x1p-1074);
  mad_tpsa_wf(a,a);
  for(int k=0;k<=170;++k) CHECK(mad_tpsa_geti(a,k)==mad_tpsa_geti(r,k));
  mad_ctpsa_setval(z,200*I); mad_ctpsa_wf(z,w);
  CHECK(cabs(mad_ctpsa_geti(w,0)/mad_cpx_wf(200*I)-1)<1e-14);
  for(int k=1;k<=170;++k) CHECK(mad_ctpsa_geti(w,k)==0);
  mad_tpsa_del(a); mad_tpsa_del(r); mad_ctpsa_del(z); mad_ctpsa_del(w); mad_desc_del(d);
}

static void mad_tpsa_scalar_square_checks(void)
{
  const desc_t *d=mad_desc_newvp(6,5,4,1,0,0);
  tpsa_t *a=mad_tpsa_newd(d,5), *b=mad_tpsa_newd(d,5),
         *r=mad_tpsa_newd(d,5), *q=mad_tpsa_newd(d,5), *v=mad_tpsa_newd(d,5);
  int len=mad_desc_maxlen(d,5);
  for(int sparse=0;sparse<2;++sparse) {
    mad_tpsa_setval(a,.25); mad_tpsa_setval(v,.125);
    for(int i=1;i<len;++i) if(!sparse || i%11==0)
      mad_tpsa_seti(a,i,0,((i%19)-9)*.001);
    mad_tpsa_copy(a,b);
    for(int mo=0;mo<=5;++mo) {
      mad_tpsa_mo(r,mo); mad_tpsa_mo(q,mo);
      mad_tpsa_mul(a,b,r); mad_tpsa_mul(a,a,q);
      for(int i=0;i<mad_desc_maxlen(d,mo);++i)
        CHECK(fabs(mad_tpsa_geti(r,i)-mad_tpsa_geti(q,i))<1e-13);
      mad_tpsa_add(a,v,r); mad_tpsa_copy(a,q); mad_tpsa_add(q,v,q);
      for(int i=0;i<mad_desc_maxlen(d,mo);++i) {
        CHECK(fabs(mad_tpsa_geti(r,i)-mad_tpsa_geti(a,i)-(i?0:.125))<1e-13);
        CHECK(fabs(mad_tpsa_geti(r,i)-mad_tpsa_geti(q,i))<1e-13);
      }
      mad_tpsa_sub(v,a,r); mad_tpsa_copy(a,q); mad_tpsa_sub(v,q,q);
      for(int i=0;i<mad_desc_maxlen(d,mo);++i)
        CHECK(fabs(mad_tpsa_geti(r,i)-mad_tpsa_geti(q,i))<1e-13);
    }
    mad_tpsa_mo(q,5); mad_tpsa_copy(a,q); mad_tpsa_mul(q,q,q);
    mad_tpsa_mo(r,5); mad_tpsa_mul(a,b,r);
    for(int i=0;i<len;++i) CHECK(fabs(mad_tpsa_geti(r,i)-mad_tpsa_geti(q,i))<1e-13);
  }
  mad_tpsa_del(a); mad_tpsa_del(b); mad_tpsa_del(r); mad_tpsa_del(q); mad_tpsa_del(v);
  mad_desc_del(d);
}

static void mad_ctpsa_scalar_square_checks(void)
{
  const desc_t *d=mad_desc_newvp(6,5,4,1,0,0);
  ctpsa_t *a=mad_ctpsa_newd(d,5), *b=mad_ctpsa_newd(d,5),
         *r=mad_ctpsa_newd(d,5), *q=mad_ctpsa_newd(d,5), *v=mad_ctpsa_newd(d,5);
  int len=mad_desc_maxlen(d,5);
  for(int sparse=0;sparse<2;++sparse) {
    mad_ctpsa_setval(a,.25); mad_ctpsa_setval(v,.125);
    for(int i=1;i<len;++i) if(!sparse || i%11==0)
      mad_ctpsa_seti(a,i,0,((i%19)-9)*.001 + I*(i%7)*.002);
    mad_ctpsa_copy(a,b);
    for(int mo=0;mo<=5;++mo) {
      mad_ctpsa_mo(r,mo); mad_ctpsa_mo(q,mo);
      mad_ctpsa_mul(a,b,r); mad_ctpsa_mul(a,a,q);
      for(int i=0;i<mad_desc_maxlen(d,mo);++i)
        CHECK(cabs(mad_ctpsa_geti(r,i)-mad_ctpsa_geti(q,i))<1e-13);
      mad_ctpsa_add(a,v,r); mad_ctpsa_copy(a,q); mad_ctpsa_add(q,v,q);
      for(int i=0;i<mad_desc_maxlen(d,mo);++i) {
        CHECK(cabs(mad_ctpsa_geti(r,i)-mad_ctpsa_geti(a,i)-(i?0:.125))<1e-13);
        CHECK(cabs(mad_ctpsa_geti(r,i)-mad_ctpsa_geti(q,i))<1e-13);
      }
      mad_ctpsa_sub(v,a,r); mad_ctpsa_copy(a,q); mad_ctpsa_sub(v,q,q);
      for(int i=0;i<mad_desc_maxlen(d,mo);++i)
        CHECK(cabs(mad_ctpsa_geti(r,i)-mad_ctpsa_geti(q,i))<1e-13);
    }
    mad_ctpsa_mo(q,5); mad_ctpsa_copy(a,q); mad_ctpsa_mul(q,q,q);
    mad_ctpsa_mo(r,5); mad_ctpsa_mul(a,b,r);
    for(int i=0;i<len;++i) CHECK(cabs(mad_ctpsa_geti(r,i)-mad_ctpsa_geti(q,i))<1e-13);
  }
  mad_ctpsa_del(a); mad_ctpsa_del(b); mad_ctpsa_del(r); mad_ctpsa_del(q); mad_ctpsa_del(v);
  mad_desc_del(d);
}

int main(void)
{
  CHECK(fabs(mad_num_fact2(171)/1.1387426212255834e155-1)<1e-14);
  CHECK(isfinite(mad_num_fact2(300)) && isinf(mad_num_fact2(301)));
  mad_tpsa_scalar_square_checks(); mad_ctpsa_scalar_square_checks();
  wf_high_order_checks();
  mad_tpsa_review_checks(); mad_ctpsa_review_checks(); complex_wrapper_checks();
  mad_tpsa_logpb_checks(); mad_ctpsa_logpb_checks();
  mad_tpsa_checks(); mad_ctpsa_checks(); io_checks();
  const desc_t *d=mad_desc_newvp(2,4,2,2,2,0);
  int nc=mad_desc_maxlen(d,4);ord_t m[4];idx_t sm[8];
  for(int i=0;i<nc;++i) {
    mad_desc_mono(d,i,4,m,NULL);int n=0;
    for(int j=0;j<4;++j)if(m[j]){sm[n++]=j+1;sm[n++]=m[j];}
    CHECK(mad_desc_isvalidsm(d,n,sm));CHECK(mad_desc_idxsm(d,n,sm)==i);
  }
  CHECK(!mad_desc_isvalidsm(d,2,(idx_t[]){0,1}));
  CHECK(!mad_desc_isvalidsm(d,2,(idx_t[]){1,256}));
  CHECK(!mad_desc_isvalidsm(d,2,(idx_t[]){1,-1}));
  CHECK(!mad_desc_isvalidsm(d,4,(idx_t[]){1,1,1,1}));
  CHECK(!mad_desc_isvalidsm(d,4,(idx_t[]){3,2,4,1}));
  tpsa_t *re=mad_tpsa_newd(d,4),*im=mad_tpsa_newd(d,4);
  mad_tpsa_setvar(re,2,1,1);mad_tpsa_setm(im,4,(ord_t[]){0,0,1,1},0,3);
  for(int mo=0;mo<=4;++mo){ctpsa_t*z=mad_ctpsa_newd(d,mo);mad_ctpsa_cplx(re,im,z);
    for(int i=0;i<mad_desc_maxlen(d,mo);++i)CHECK(cabs(mad_ctpsa_geti(z,i)-mad_tpsa_geti(re,i)-I*mad_tpsa_geti(im,i))<1e-14);
    mad_ctpsa_del(z);}
  mad_tpsa_del(re);mad_tpsa_del(im);mad_desc_del(d);
  d=mad_desc_newv(1,8);ctpsa_t*a=mad_ctpsa_newd(d,8),*c=mad_ctpsa_newd(d,8);
  for(int side=-1;side<=1;side+=2)for(int mo=1;mo<=8;++mo){
    cpx_t z=-2+side*.1*I;mad_ctpsa_setvar(a,z,1,1);mad_ctpsa_mo(c,mo);mad_ctpsa_acosh(a,c);
    CHECK(cabs(mad_ctpsa_geti(c,1)-1/(csqrt(z-1)*csqrt(z+1)))<1e-13);
    mad_ctpsa_cosh(c,c);for(int i=0;i<=mo;++i)CHECK(cabs(mad_ctpsa_geti(c,i)-mad_ctpsa_geti(a,i))<1e-12);
  }
  mad_ctpsa_setvar(a,I,1,1);mad_ctpsa_atanh(a,c);CHECK(cabs(mad_ctpsa_geti(c,1)-.5)<1e-14);
  mad_ctpsa_acoth(a,c);CHECK(cabs(mad_ctpsa_geti(c,1)-.5)<1e-14);
  mad_ctpsa_del(a);mad_ctpsa_del(c);mad_desc_del(d);
  printf("PASS STRICT=%d: %d checks\n",TPSA_STRICT,checks);return 0;
}
