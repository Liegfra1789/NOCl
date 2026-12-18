#include <iostream>
#include <cmath>
#include <vector>
#include "matrixclass.h"
#include "functions.h"


int main(){
matrix T= iniT(1,1,10);
matrix V= iniV(1,1,10);
matrix H= T+V ; 

//Diagonalisiere T
std::vector<double> eigenwerteT;
std::vector<double> eigenvekT;
matrix EigenvekT(10,10,eigenvekT);
    T.sydiag(eigenwerteT,EigenvekT);
        std::cout<<"Eigenwerte von T: \n";
    vekauslesen(eigenwerteT,10);
     /*   std::cout<<"Eigenvektoren von T: \n";
    EigenvekT.auslesen();
    */
//Diagonalisiere V
std::vector<double> eigenwerteV;
std::vector<double> eigenvekV;
matrix EigenvekV(10,10,eigenvekV);
    V.sydiag(eigenwerteV,EigenvekV);
        std::cout<<"Eigenwerte von V: \n";
    vekauslesen(eigenwerteV,10);
     /*   std::cout<<"Eigenvektoren von V: \n";
    EigenvekV.auslesen();
    */
//Diagonalisiere H
std::vector<double> eigenwerteH;
std::vector<double> eigenvekH;
matrix EigenvekH(10,10,eigenvekH);
    H.sydiag(eigenwerteH,EigenvekH);
        std::cout<<"Eigenwerte von H: \n";
    vekauslesen(eigenwerteH,10);
      /*  std::cout<<"Eigenvektoren von H: \n";
    EigenvekH.auslesen();
     */
    }














