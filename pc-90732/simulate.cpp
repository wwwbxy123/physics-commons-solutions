// Illustration: mean exit time of the underdamped Langevin equation for U = q^2/2 - q^3/3, gamma = delta*eps/I, I = 6/5
#include <cstdio>
#include <cmath>
#include <random>
#include <thread>
#include <vector>
#include <cstdlib>
int main(int c, char** v){
  double eps=atof(v[1]), delta=atof(v[2]); int n=atoi(v[3]), nt=atoi(v[4]); double A=atof(v[5]);
  double g=delta*eps/1.2, h=0.02; double a=std::exp(-g*h), s=std::sqrt(eps*(1-a*a));
  std::vector<double> sum(nt,0), sq(nt,0); std::vector<std::thread> T;
  for(int t=0;t<nt;t++) T.emplace_back([&,t]{
    std::mt19937_64 R(1000*t+17); std::normal_distribution<double> N;
    for(int i=0;i<n/nt;i++){ double q=0,p=0; long k=0;
      while(q<1.3){ // BAOAB
        p-=0.5*h*(q-q*q); q+=0.5*h*p; p=a*p+s*N(R); q+=0.5*h*p; p-=0.5*h*(q-q*q); k++; }
      double x=k*h; sum[t]+=x; sq[t]+=x*x; } });
  for(auto&t:T) t.join();
  double S=0,Q=0; for(int t=0;t<nt;t++){S+=sum[t];Q+=sq[t];} int N=(n/nt)*nt; double m=S/N, e=std::sqrt((Q/N-m*m)/N);
  double pred=2*M_PI/A*std::exp(1/(6*eps));
  printf("eps %.4f delta %.2f gamma %.5f mean %.5g +- %.2g  prediction 2pi/(omega0 A) e^{dU/eps} = %.5g  ratio %.4f +- %.4f\n",eps,delta,g,m,e,pred,m/pred,e/pred);
}
