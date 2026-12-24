// G4: smooth only the last 0.02 sigma of the shifted LJ potential.
// Include the fixed force engine and use its Verlet list for the patch.
#include "ka_verlet.cpp"
extern "C" void* smooth_new(int n,double L,const int*ty,double skin){
  if(n<2||L<3*(2.5+skin)||skin<=0)return nullptr;
  return new System(n,L,ty,skin);
}
extern "C" void smooth_free(void*p){delete static_cast<System*>(p);}
extern "C" double smooth_force(void*p,const double*x,double*out) {
    System& a=*static_cast<System*>(p);
    for(int i=0;i<a.n;i++)a.x[i]=read(x+3*i);
    double U=a.forces();
    for(int h=0;h<3;h++){
       const double sig=a.sig[h],e=a.eps[h];
       const double near2=2.48*2.48*sig*sig, far2=6.25*sig*sig;
       constexpr double q0=.4*.4*.4*.4*.4*.4;
       for(int i=0;i<a.n;i++){
         Vec d=a.disp[i];
         for(auto k:a.pairs[i][h]){
           Vec v=k.dx+(d-a.disp[k.j]);
           double r2=v.size2();
           if(r2<=near2||r2>=far2)continue;
           double r=std::sqrt(r2),q=sig*sig/r2,z=(r/sig-2.48)*50.;
           q=q*q*q;
           double V=4.*e*(q*(q-1.)-q0*(q0-1.));
           double f=24.*e*q*(2.*q-1.)/r2;
           double add=z*z*(2.*z-3.);
           double dif=300.*z*(z-1.)/sig;
           U+=add*V;
           Vec corr=v*(add*f-dif*V/r);
           a.f[i]+=corr;a.f[k.j]-=corr;
         }
       }
    }
    for(int i=0;i<a.n;i++)write(out+3*i,a.f[i]);
    return U;
}
