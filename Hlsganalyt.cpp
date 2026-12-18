#include <iostream>
#include <cmath>
#include <vector>
#include <algorithm>
#include "matrixclass.h"
#include "functions.h"



int main(){
int n=4;
std::vector<double> pot={2,0.1,0,0.1,0.1,2,0.1,0,0,0.1,2,0.1,0.1,0,0.1,2};
matrix potential(4,4,pot);
std::vector<double> ew;
matrix ev(4,4);
potential.sydiag(ew,ev);
//vekauslesen(ew,4);

std::vector<double> omega(4);
for(int i=0;i<4;i++){
omega[i]=sqrt(ew[i]);
}

//vekauslesen(omega,4);
//Berechne eigenwerte des hamiltonops durch ausnutzen der durh orth trafo erlangten
//separabilitaet
//Nehme in jeder Dimension 3 Basisfunktion
int m=std::pow(n,4);
std::vector<double>Hew(m);

for(int k=0;k<n;k++){
    for(int l=0;l<n;l++){
        for(int j=0;j<n;j++){
            for(int i=0;i<n;i++){
                Hew[k*n*n*n+l*n*n+j*n+i]=omega[0]*(i+0.5)+omega[1]*(j+0.5)+omega[2]*(l+0.5)+omega[3]*(k+0.5);
                //Hew[k*n*n*n+l*n*n+j*n+i]=1*(i+0.5)+1*(j+0.5)+1*(l+0.5)+1*(k+0.5);
            }
        }
    }
}
//vekauslesen(Hew,81);

std::sort(Hew.begin(),Hew.end());
vekauslesen(Hew,20);











}