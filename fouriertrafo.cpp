#include <iostream>
#include <cmath>
#include <vector>
#include "matrixclass.h"
#include "functions.h"
#include "hamiltonopclass.h"
#include <random>
#include <fstream>
#include <iomanip>
#include <complex>


int main(){
double hquer=1.0;
std::string autokor="autokorrelation1.dat"; //{"/home/lorenz/..."};
std::ifstream cin;
cin.open(autokor);
std::vector<std::complex<double>> autokorrelationsvektor(2000);
for(size_t i = 0UL; i < 2000UL; ++i){
    cin >> autokorrelationsvektor[i];
}
cin.close();

std::cout<<autokorrelationsvektor[0]<<"\n";
double gesamtdeltat=1984.41960;
int zeitpunktsanzahl=2000;

std::vector<double> zeitgitterpunkte = zeitgitter(gesamtdeltat, zeitpunktsanzahl);
std::vector<double> frequenzgrenzen={0.7*0.0367493,1.7*0.0367493};
std::vector<double> sigma=absorptionskoeff_berechnen_aus_autokorrelation(zeitgitterpunkte,autokorrelationsvektor,frequenzgrenzen,hquer);


}