// Abbritti and Fahr (ECB WP 1321; JME 2013), detrended. Used once to check qhp/abbritti_fahr.py (Dynare 6.0 under Octave 8.4);
// not needed to run anything. dynare abbritti_fahr.mod -DPRUNE=1 [-DPSI=0.001 for symmetric costs]
var y c i k n h v u m q s w Om cw cwp tau om J N phi Pi R Q x lF lz;
varexo ez eF em;
parameters nss sss qss uss mss vss phiss ky yss kss iss mrsss dJ dN wss Jss Nss css beta sig_phi eps alpha delta rho bben vth eta phip phiw psi wpi wr wdy rhoz rhoF gam Theta mbar kappa chi Pistar deltap;
@#ifndef PSI
@#define PSI = 35000
@#endif
beta=0.992; sig_phi=4; eps=6; alpha=0.7; delta=0.025; rho=0.35*0.09/(0.91*(1-0.35)); bben=0.85; vth=0.4; eta=0.4;
phip=22.7; phiw=25; psi=@{PSI}; wpi=1.5; wr=0.85; wdy=0; rhoz=0.95; rhoF=0.85; gam=1.004; Theta=6; Pistar=1;
deltap=gam-(1-delta);
// steady state by hand
nss=0.91; sss=0.35; qss=0.9; uss=1-(1-rho)*nss; mss=sss*uss; vss=mss/qss; mbar=mss/(uss^vth*vss^(1-vth));
phiss=(eps-1)/eps; ky=(1-alpha)*phiss/(1-beta*(1-delta)/gam); yss=nss*ky^((1-alpha)/alpha); kss=ky*yss; iss=kss*(1-(1-delta)/gam);
mrsss=phiss*alpha^2*yss/nss;
dJ=1-(1-rho)*beta; dN=1-(1-rho)*beta*(1-sss);
wss=(eta*alpha*phiss*yss/nss/dJ+(1-eta)*(bben+mrsss/(1+sig_phi))/dN)/(eta/dJ+(1-eta)/dN);
Jss=(alpha*phiss*yss/nss-wss)/dJ; Nss=(wss-bben-mrsss/(1+sig_phi))/dN;
css=yss-iss-qss*Jss*vss; kappa=qss*Jss/css; chi=mrsss/css;
model;
exp(lF)/c = beta*R*exp(lF(+1))/(c(+1)*gam*Pi(+1));
N = w*h - bben - chi*c*h^(1+sig_phi)/(1+sig_phi) + (1-rho)*beta*(exp(lF(+1))/exp(lF))*(c/c(+1))*(1-s(+1))*N(+1);
phip*(Pi-Pistar)*Pi = eps*(phi+phip*(Pi-Pistar)^2/2) - (eps-1) + beta*(exp(lF(+1))/exp(lF))*(c/c(+1))*(y(+1)/y)*phip*(Pi(+1)-Pistar)*Pi(+1);
y = exp(lz)*(n*h)^alpha*k^(1-alpha);
k = (1-delta)*k(-1)/gam + i;
x = gam*i/k(-1);
Q = 1 + Theta*(x-deltap);
Q = (1-alpha)*phi*y/k + (beta/gam)*(exp(lF(+1))/exp(lF))*(c/c(+1))*((1-delta)*Q(+1) - (Theta/2*(x(+1)-deltap)^2 - Theta*(x(+1)-deltap)*x(+1)));
J = alpha*phi*y/n - w*h*(1+cw) + (1-rho)*beta*(exp(lF(+1))/exp(lF))*(c/c(+1))*J(+1);
J = kappa*c/(exp(lF)*q);
cw = (phiw-1)/2*(Om-gam*Pistar)^2 + (exp(-psi*(Om-gam*Pistar)) + psi*(Om-gam*Pistar) - 1)/psi^2;
cwp = (phiw-1)*(Om-gam*Pistar) + (1-exp(-psi*(Om-gam*Pistar)))/psi;
Om = Pi*gam*w/w(-1);
tau = 1 + cw + cwp*Om - (1-rho)*(beta/gam)*(exp(lF(+1))/exp(lF))*(c/c(+1))*(h(+1)/h)*cwp(+1)*Om(+1)^2/Pi(+1);
om = eta/(eta+(1-eta)*tau);
om*J = (1-om)*N;
(1+cw)*chi*c*h^sig_phi = phi*alpha^2*y/(n*h) + (tau-1-cw)*(w-chi*c*h^sig_phi);
R/(gam*Pistar/beta) = (R(-1)/(gam*Pistar/beta))^wr*((Pi/Pistar)^wpi*(y/y(-1))^wdy)^(1-wr)*exp(em);
n = (1-rho)*n(-1) + m;
m = mbar*u^vth*v^(1-vth);
u = 1-(1-rho)*n(-1);
q = m/v;
s = m/u;
c + i = y*(1-phip*(Pi-Pistar)^2/2) - kappa*c/exp(lF)*v - cw*w*h*n - Theta/2*(x-deltap)^2*k(-1)/gam;
lz = rhoz*lz(-1) + ez;
lF = rhoF*lF(-1) + eF;
end;
steady_state_model;
n=0.91; s=0.35; q=0.9; h=1; u=1-(1-rho)*n; m=s*u; v=m/q;
phi=(eps-1)/eps; Pi=Pistar; R=gam*Pistar/beta; Q=1; x=deltap; lF=0; lz=0;
kyr=(1-alpha)*phi/(1-beta*(1-delta)/gam); y=n*kyr^((1-alpha)/alpha); k=kyr*y; i=k*(1-(1-delta)/gam);
mrs_=phi*alpha^2*y/n; dJ_=1-(1-rho)*beta; dN_=1-(1-rho)*beta*(1-s);
w=(eta*alpha*phi*y/n/dJ_+(1-eta)*(bben+mrs_/(1+sig_phi))/dN_)/(eta/dJ_+(1-eta)/dN_);
J=(alpha*phi*y/n-w)/dJ_; N=(w-bben-mrs_/(1+sig_phi))/dN_;
c=y-i-q*J*v; Om=gam*Pistar; cw=0; cwp=0; tau=1; om=eta;
end;
shocks;
var ez; stderr 0.0054;
var eF; stderr 0.012;
var em; stderr 0.00115;
end;
steady; check;
@#ifndef PRUNE
@#define PRUNE = 0
@#endif
@#if PRUNE == 1
stoch_simul(order=2, periods=100200, drop=200, nograph, noprint, irf=0, pruning);
@#else
stoch_simul(order=2, periods=100200, drop=200, nograph, noprint, irf=0);
@#endif
sim = oo_.endo_simul'; names = M_.endo_names;
exo = oo_.exo_simul; exonames = M_.exo_names; ss = oo_.steady_state;
save('-v7', 'sim.mat', 'sim', 'names', 'exo', 'exonames', 'ss');
dr = oo_.dr; lead_lag = M_.lead_lag_incidence; 
save('-v7', 'dr.mat', '-struct', 'dr');
