#include <iostream>
#include <cmath>
#include <vector>
#include "matrixclass.h"
#include "functions.h"

int main(){
int n=20;
double mass=1;
double hquer=1;
double omega =1;

matrix T=iniT(hquer,omega,n);
matrix x=inix(hquer,omega,mass,n);

std::vector<double> gitterpunkte;
std::vector<double> zetavek;
matrix Zetas(n,n,zetavek);
x.sydiag(gitterpunkte,Zetas);

matrix Tstrich= Zetas.transponiert()*T*Zetas;

matrix V=iniDVRV(omega,mass,gitterpunkte,n);
matrix H=Tstrich+V;
H.auslesen();

std::vector<double>Heigenwerte;
matrix Heigenvektoren(n,n);
H.sydiag(Heigenwerte,Heigenvektoren);

std::vector<double>Heigenexakt(n);
for(int i=0;i<n;i++){
Heigenexakt[i]=i+0.5;
}
std::vector<double> eigendiff(n);
for(int i=0;i<n;i++){
eigendiff[i]=Heigenexakt[i]-Heigenwerte[i];
}

std::cout<<"Differenz zu den exakten Eigenwerten: \n";
vekauslesen(eigendiff,n);

std::cout<<"Eigenwerte der Hamiltonmatrix: \n";
vekauslesen(Heigenwerte,n);

/*matrix A(3,3);
A.einlesen();
A.auslesen();
*/


}