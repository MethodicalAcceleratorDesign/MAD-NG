#include "mad_ctpsa.hpp"
#include <cassert>
#include <cmath>
#include <cstdio>

extern "C" int check_cpp_tpsa_capture() {
  using namespace mad;
  const desc_t *d=mad_desc_newvp(2,4,0,0,0,0);
  tpsa_t *xr=mad_tpsa_newd(d,4), *yr=mad_tpsa_newd(d,4);
  mad_tpsa_setvar(xr,0,1,.3); mad_tpsa_setvar(yr,0,2,.2);
  {
    tpsa_ref x(xr),y(yr);
    tpsa blank(x); assert(blank.isnul()); blank=x;
    assert(blank[1] == .3);
    auto tmp=x+2.; auto *saved=tmp.ptr();
    tpsa captured=tmp;
    assert(captured.ptr()==saved && tmp.ptr()==nullptr);
    assert(captured[0]==2. && captured[1]==.3);
    ctpsa z(x,y);
    assert(std::abs(fval(z))==0);
    tpsa re=real(z),im=imag(z);
    assert(re[1]==.3 && re[2]==0 && im[1]==0 && im[2]==.2);
    auto sc=sincosq(z);
    auto *ps=sc.first.ptr(), *pc=sc.second.ptr();
    ctpsa s=sc.first,c=sc.second;
    assert(s.ptr()==ps && c.ptr()==pc);
    assert(sc.first.ptr()==nullptr && sc.second.ptr()==nullptr);
    assert(std::abs(s[0]-CPX(1))<1e-15 && std::abs(c[0]-CPX(1))<1e-15);
    assert(std::abs(s[1]-CPX(-.05))<1e-15);
    assert(std::abs(c[2]-CPX(0,-.1))<1e-15);
  }
  mad_tpsa_del(xr); mad_tpsa_del(yr); mad_desc_del(d);
  std::puts("C++ TPSA capture and complex conversions: PASS");
  return 0;
}
