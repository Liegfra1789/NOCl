#include <iostream>
#include <cmath>
#include <vector>
#include "matrixclass.h"
#include "functions.h"
#include <random>


int main(){

matrix<std::complex<double>> A(3,3);
std::cout <<" Gebe die Eintraege der komplexen 3 x 3 Matri A ein \n";
A.einlesen();

matrix<double> B(3,3);
for(int j=0;j<3;j++){
    for(int i=0;i<3;i++){
        B(i,j)=real(A(i,j));

    }
}

std::cout<<"--------------"<<"\n";
std::vector<double> Aew(3);
matrix<std::complex<double>> Aev(3,3);
A.hermdiag(Aew,Aev);
vekauslesen(Aew,Aew.size());

std::vector<double> Bew(3);
matrix<double> Bev(3,3);
B.sydiag(Bew,Bev);
vekauslesen(Bew,Bew.size());

}