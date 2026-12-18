#include <iostream>
#include <cmath>
#include <vector>
#include "matrixclass.h"
#include "functions.h"
#include "hamiltonopclass.h"
#include <random>

double potential(double x1, double x2, double x3, double x4){
double V= 0.5*(x1*x1+x2*x2+x3*x3+x4*x4)+0.1*(x1*x2+x2*x3+x3*x4+x4*x1);
return V;
}

int main(){
int n=10;
int f=4;
int g=std::pow(n,f);
std::vector<double> mass= {1,1,1,1};
std::vector<double> hquer= {1,1,1,1};
std::vector<double> omega= {1,1,1,1};
std::vector<matrix<double>> T(f,matrix<double>(n,n));
std::vector<matrix<double>> x(f,matrix<double>(n,n)); 


for(int i=0;i<f;i++){
T[i]=iniT(hquer[i],omega[i],n);
x[i]=inix(hquer[i],omega[i],mass[i],n);    
}

std::vector<matrix<double>> zetaveks(f,matrix<double>(n,n));
std::vector<std::vector<double>> gitterpunkte(f);

for(int i=0;i<f;i++){
matrix<double> Zetas(n,n);
std::vector<double> gp (n);
x[i].sydiag(gp,Zetas);
zetaveks[i]=Zetas;
gitterpunkte[i]=gp;
}

//Transformiere die T-Matrizen in die DVR-Basis
std::vector<matrix<double>> Tstrich(f,matrix<double>(n,n));
for(int i=0;i<f;i++){
Tstrich[i]= zetaveks[i].transponiert()*T[i]*zetaveks[i];
}


//schreibe einen n^f langen vektor mit den potentialwerten an den gitterpunkten aus
std::vector<double> potwerte (std::pow(n,f));
std::vector<int> basisgroessen={n,n,n,n};
std::vector<int> indices;
for(int i=0;i<std::pow(n,f);i++){
    indices=indexuesetz(i,basisgroessen);  
    potwerte[i]=potential(gitterpunkte[0][indices[0]],gitterpunkte[1][indices[1]],gitterpunkte[2][indices[2]],gitterpunkte[3][indices[3]]);
}


Hamiltonoperator Hstrich(Tstrich,potwerte);
//Erstelle Ausgangsvektor fuer das Lanczosverfahren

/*std::vector<double>psinull(std::pow(n,f));
for(int i=0;i<std::pow(n,f);i++){
if(i==indexruecksetz({0,0,0,0},{n,n,n,n})){
    psinull[i]=1.0;
}else{
    psinull[i]=0.0;
}
}
*/

std::vector<double> testvektor(vekeintragsprod(basisgroessen,f));
for(int i=0;i<vekeintragsprod(basisgroessen,f);i++){
    std::mt19937 endschinn(i);
    std::uniform_real_distribution<double> lol(0.0,1.0);
    testvektor[i]=lol(endschinn);
    //std::cout<< testvektor[i] << "\n";
}

std::vector<double> psi0 = normvek(testvektor);


int krylovgroesse=10;
std::vector<double> result =lanczos(Hstrich,psi0,krylovgroesse);
std::vector<double> eigenwerte(krylovgroesse);
   for(int i=0;i<krylovgroesse;i++){
    eigenwerte[i]=result[i];
   }
vekauslesen(eigenwerte,krylovgroesse);
std::cout<<"----------------- \n";

double grundzustandsenergie=eigenwerte[0];
std::cout<<"Grundzustandsenergie E0 = "<<grundzustandsenergie<< "\n";

//Teste nun dass er auch den richtigen Eigenvektor findet

std::vector<double> grundzustand(g);
for(int i;i<g;i++){
    grundzustand[i]=result[i+krylovgroesse];
   }
std::vector<double> Hpsiresult=Hstrich*grundzustand;
std::vector<double> diffvektor(g);
for(int i=0;i<g;i++){
diffvektor[i]= Hpsiresult[i]-grundzustandsenergie*grundzustand[i];

}

double normdiff=norm(diffvektor);
std::cout<<"Norm von (Hpsi0-E0psi0) = "<< normdiff << "\n";


}