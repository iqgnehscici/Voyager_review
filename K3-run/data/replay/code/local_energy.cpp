// Stable potential differences relative to a fixed nearly stationary point.
// Reuse an immutable neighbor list with skin .20 only for displacements <.08.
#include "ka_verlet.cpp"
extern "C" void* energy_anchor(int n,double L,const int*ty,const double*x){
  if(n<2||L<3*2.70)return nullptr;
  System *p=new System(n,L,ty,.20);
  for(int i=0;i<n;i++)p->x[i]=read(x+3*i);
  p->build();
  return p;
}
extern "C" void energy_release(void*p){delete static_cast<System*>(p);}
static inline double sw(double q){
   if(q>=6.25)return 0.;
   if(q<=2.48*2.48)return 1.;
   double z=(std::sqrt(q)-2.48)*50.;
   return (1.-z)*(1.-z)*(1.+2.*z);
}
extern "C" double energy_change(void*p,const double*displacement) {
    System &a=*static_cast<System*>(p);
    double sum=0.;
    for(int i=0;i<a.n;i++){
      const Vec d=read(displacement+3*i);
      for(int h=0;h<3;h++){
        const double sig=a.sig[h],eps=4.*a.eps[h],s2=sig*sig;
        constexpr double q0=.4*.4*.4*.4*.4*.4;
        for(auto k:a.pairs[i][h]){
           Vec v=k.dx,w=d-read(displacement+3*k.j);
           // Change of squared length without subtracting the squares.
           double delta=2*(v.x*w.x+v.y*w.y+v.z*w.z)+w.size2();
           double A=v.size2(),B=A+delta;
           if(std::min(A,B)>=6.25*s2)continue;
           double a0=s2/A,b=s2/B;
           double q=a0*a0*a0,r=b*b*b;
           double ch=-a0*delta/B*(a0*a0+a0*b+b*b);
           double w1=sw(B/s2),w0=sw(A/s2);
           sum+=eps*(ch*(r+q-1.)*w1+(q-q0)*(q+q0-1.)*(w1-w0));
        }
      }
    }
    return sum;
}
