#include "mad_ctpsa.hpp"
#include <cassert>

int main()
{
  const auto *d = mad_desc_newv(1,4);
  auto *a = mad_tpsa_newd(d,4), *b = mad_tpsa_newd(d,2);
  mad_tpsa_setvar(a,2,1,1);
  mad_tpsa_setvar(b,3,1,2);
  {
    mad::tpsa_ref re(a), im(b);
    mad::ctpsa c(re), z(re,im);
    assert(c.mo() == 4 && c[0] == mad::CPX(2,0) && c[1] == mad::CPX(1,0));
    assert(z.mo() == 4 && z[0] == mad::CPX(2,3) && z[1] == mad::CPX(1,2));
    assert(mad::fval(z.ptr()) == mad::CPX(2,3));
  }
  mad_tpsa_del(a); mad_tpsa_del(b); mad_desc_del(d);
}
