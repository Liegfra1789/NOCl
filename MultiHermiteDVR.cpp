#include <iostream>
#include <cmath>
#include <vector>
#include "matrixclass.h"
#include "functions.h"
#include "hamiltonopclass.h"
#include <random>

double potential(double x1, double x2, double x3, double x4){
double V= 0.5*(x1*x1+x2*x2+x3*x3+x4*x4)+0.1*(x1*x2+x2*x3+x3*x4+x4*x1) ;
return V;
}

int main(){
int n=5;
int f=4;
std::vector<double> mass= {1,1,1,1};
std::vector<double> hquer= {1,1,1,1};
std::vector<double> omega= {1,1,1,1};
std::vector<matrix> T(f,matrix(n,n));
std::vector<matrix> x(f,matrix(n,n)); 


for(int i=0;i<f;i++){
T[i]=iniT(hquer[i],omega[i],n);
x[i]=inix(hquer[i],omega[i],mass[i],n);    
}

std::vector<matrix> zetaveks(f,matrix(n,n));
std::vector<std::vector<double>> gitterpunkte(f);

for(int i=0;i<f;i++){
matrix Zetas(n,n);
std::vector<double> gp (n);
x[i].sydiag(gp,Zetas);
zetaveks[i]=Zetas;
gitterpunkte[i]=gp;
}

//Transformiere die T-Matrizen in die DVR-Basis
std::vector<matrix> Tstrich(f,matrix(n,n));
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



//Stelle nun die H Matrix auf als Summe der "großen" T Matrix, welche aus der Folge der kleinen T Matrizen erhalten wird und der POtentialmatrix 
matrix H(std::pow(n,f),std::pow(n,f));
    for(int j=0;j<std::pow(n,f);j++){
        std::vector<int> spaltenindice = indexuesetz(j,basisgroessen);
        for(int i=0;i<std::pow(n,f);i++){
            std::vector<int> zeilenindice = indexuesetz(i,basisgroessen);
            H(i,j)=Tgroßelem(zeilenindice,spaltenindice,Tstrich)+potwerte[i]*d(i,j);
        }
    }


//Diagonalisiere die so erhaltene Matrix 
matrix eigenveks(std::pow(n,f),std::pow(n,f));

std::vector<double> ew;
H.sydiag(ew,eigenveks);

vekauslesen(ew,20);


//stelle als test der programmierten Hpsi anwendung die H matrix durch skalarprodukt aus psistrich und Hpsi auf,
//Diagonalisiere diese und vergleiche die eigenwerte und schaue, ob durch anwendung der h matrix auf den eigenvektor zum tiefsten eigenwert dieser als ergebnis mal eigenvektor rauskommt

/*
Hamiltonoperator Hstrich(Tstrich,potwerte);

std::vector<double> testvektor(vekeintragsprod(basisgroessen,f));
for(int i=0;i<vekeintragsprod(basisgroessen,f);i++){
    std::mt19937 endschinn(i);
    std::uniform_real_distribution<double> lol(0.0,1.0);
    testvektor[i]=lol(endschinn);
    //std::cout<< testvektor[i] << "\n";
}

std::vector<double> normtestvektor = normvek(testvektor);

matrix normtestvektormatrix(vekeintragsprod(basisgroessen,f),1,normtestvektor);

matrix R= H*normtestvektormatrix;
std::vector<double> Rvektor=R.vekm_;

std::vector<double> ergebnisvektor= Hstrich*normtestvektor;

for(int i=0;i<vekeintragsprod(basisgroessen,f);i++){
    std::cout << Rvektor[i]- ergebnisvektor[i]<<"\n";
}





std::vector<double> zeilenbasisvektor(vekeintragsprod(basisgroessen,f));
for(int k=0;k<vekeintragsprod(basisgroessen,f);k++){
    zeilenbasisvektor[k]=0.0;
}

std::vector<double> spaltenbasisvektor=zeilenbasisvektor;
matrix Hstrichmatrix(vekeintragsprod(basisgroessen,f),vekeintragsprod(basisgroessen,f));
for(int j=0;j<vekeintragsprod(basisgroessen,f);j++){
    spaltenbasisvektor[j]=1.0;
    for(int i=0;i<vekeintragsprod(basisgroessen,f);i++){
        zeilenbasisvektor[i]=1;
        Hstrichmatrix(i,j)= skalarprodukt(zeilenbasisvektor,Hstrich*spaltenbasisvektor);
        zeilenbasisvektor[i]=0.0;
}
spaltenbasisvektor[j]=0.0;

}
*/
}