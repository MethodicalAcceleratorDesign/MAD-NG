Regular elliptic Gaussian limit - release review,2026-11-21
==========================================================

Confirmed counterexample: nv6,mo3,np2,po1; x=X.x,y=X.y;
sigx=1+X.a,sigy=1+X.b. With K=1/(2*pi*epsilon0), the coefficient
of x*a in Ex/K was-.5; the exact linear field x/[sigx*(sigx+sigy)]
gives-.75. The centered low-order shortcut was correct at mo1/2.
A second defect was Gx=Gy=0 at the exact round origin, whereas both
elliptic and displaced-round limits are K/(4*sig^2).

Derivation
----------
Let S=(sigx^2+sigy^2)/2,delta=(sigx^2-sigy^2)/(2*S),
A=x^2/(2*S),B=y^2/(2*S),r=A+B. Substituting u=S/(S+t) in
the exact Gaussian integral gives
 Ex=K*x/(2*S)*integral_0^1 F_x(u)du,
 F_x=exp[-u*(A/(1+delta*u)+B/(1-delta*u))]
     /[(1+delta*u)^(3/2)*(1-delta*u)^(1/2)].
Ey exchanges the exponents3/2and1/2 and the outer x for y.

At a nominal round beam delta has zero constant. Write
 F=e^(-r*u)*sum delta^n*C_n(u).
With C0=1, the exact coefficient recurrence is
 n*C_n=sum_{k=1}^n [alpha_k*u^k+k*beta_k*u^(k+1)]*C_(n-k),
 alpha_odd=-1forEx,+1forEy; alpha_even=2;
 beta_odd=A-B; beta_even=-r.
C_n has degrees nthrough2n. No fitted quadrature or physics callback
is used in production. Its integral uses I_j(r)=integral_0^1 u^j exp(-r*u)du.
The nilpotent part of r is Taylor-expanded exactly through the allocated
TPSA order. Both series terminate by that order; zero delta powers stop early.
The scalar moments use stable upward recurrence only for r above their
maximum index, otherwise a positive convergent series.

 Gx=K/(4*S)*integral F_x*(1-2*A*u/(1+delta*u))du;
 Gy=K/(4*S)*integral F_y*(1-2*B*u/(1-delta*u))du.
The existing sigdif branch still selects the nominal round approximation:
its nominal widths are replaced by their mean while their separate knobs
are retained. Tied widths and scalar widths keep the direct fast field.
The centered exact linear shortcut also remains unchanged.

Validation
----------
- All16222 track tests pass, including two new tests for nonuniform parameter
  orders3/2,cubic spatial terms,mixed knobs,and finite G limits.
- gauss-round-reference.mad compares all coefficients with independent RK8
  integration of the Gaussian integral:24configurations,spatial orders1/3,
  parameter orders1/2/3,offsets0/.1/1/10sigma. Maximum normalized discrepancy
  1.526e-12 with256steps; worst reference error contracts by~256on step doubling.
- No C/C++ counterpart of this field function exists; beambeam uses Lua.

Cost controls (three fresh processes,median microseconds per field call)
------------------------------------------------------------------------
                       previous        corrected
scalar widths           .202            .176
scalar widths,TPSA      9.50            10.59
tied width knobs       11.46            13.00
independent widths     11.33(wrong)     51.29(correct)
These isolated controls are not Twiss timings. The necessary independent
width derivatives cost more; ordinary TPSA paths differ by~1-1.5microseconds
in this control. Scalar-particle path is faster. No blanket no-slowdown claim.

Exact first-order specialization
--------------------------------
When delta^2 is zero and G is not requested, C1 gives directly
 Ex=K*x/(2*S)*(I0+delta*(A-B)*I2-delta*I1),
 Ey=K*y/(2*S)*(I0+delta*(A-B)*I2+delta*I1).
Use this identity instead of building the generic polynomial tables.
The shared field/G reference now also checks every plain-field coefficient,
so this fast case is covered independently. The unit covers po1andpo3.
Latest three-process medians: scalar .200->.163microseconds; nonlinear
map8.94->9.23;tied knobs10.91->11.28;independent widths11.20(wrong)
->41.20(correct). The corrected special case is~20%cheaper than the initial
51.29microsecond implementation. Process/JIT variation remains visible;
these are local field costs, not an end-to-end Twiss speed claim.
