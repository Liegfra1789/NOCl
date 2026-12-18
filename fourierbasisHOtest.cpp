#include <iostream>
#include <cmath>
#include <vector>
#include "matrixclass.h"
#include "functions.h"
#include "hamiltonopclass.h"
#include <random>




double potential(double x){
    double v=0.5*x*x;
    return v;
}



int main(){
int n=100; //Gittergroesse
double masse=1.0;
double hquer=1.0;
// 1-dim system, d.h. eine Tstrich matrix und ein potentialvektor
//waehle als basis fourierbasis
std::vector<double> ortsgrenzen={-4,4};
std::vector<double> ortsgitterpunkte=ortsgitter(hquer,ortsgrenzen,n);
matrix<std::complex<double>> Tstrich=fourierbasisT(hquer,masse,ortsgitterpunkte,n);

std::vector<double> V(n);
for(int i=0;i<n;i++){
    V[i]=potential(ortsgitterpunkte[i]);
}

//definiere Hamiltonian
std::vector<matrix<std::complex<double>>> Tvektor(1,matrix<std::complex<double>>(n,n));
Tvektor[0]=Tstrich;
Hamiltonoperator H(Tvektor,V);


matrix<std::complex<double>> test(n,n);
for(int j=0;j<n;j++){
    Tstrich(j,j)=Tstrich(j,j)+V[j];
    }
std::vector<double> ew(n);
matrix<std::complex<double>> eigenvektoren(n,n);
std::cout<<"Eigenwerte der Fouriermatrix: \n";
Tstrich.hermdiag(ew,eigenvektoren);
vekauslesen(ew,ew.size());

//erzeuge zufaelligen startvektor fuer lanczos methode
std::vector<std::complex<double>> testvektor(n);
for(int i=0;i<n;i++){
    std::mt19937 endschinn(i);
    std::uniform_real_distribution<double> lol(0.0,1.0);
    testvektor[i]={lol(endschinn),lol(endschinn)};
    //std::cout<< testvektor[i] << "\n";
}
for(int i=0;i<n;i++){
    std::mt19937 endschinn(i);
    std::uniform_real_distribution<double> lol(0.0,1.0);
    //testvektor[i].imag(0.0);
    //std::cout<< testvektor[i].real() << testvektor[i].imag()<< "\n";
}

std::vector<std::complex<double>> psi0=normvek(testvektor);


//nutze lanczos methode zum finden des grundzustands(sollte 0.5 sein)
int krylovdim=20;
std::vector<double> eigenwerte=eigenwertelanczos(H,psi0,krylovdim);
std::cout<<"Es folgt der Lanczosgrundzustand: \n";
std::cout<<eigenwerte[0]<<"\n";

}