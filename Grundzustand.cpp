#include <iostream>
#include <cmath>
#include <vector>
#include "matrixclass.h"
#include "functions.h"
#include "hamiltonopclass.h"
#include <random>


double r2(double rv, double rd, double theta, double mO, double mN){

double r=sqrt((mO*rv/(mO+mN))*(mO*rv/(mO+mN))+rd*rd+2*rv*rd*cos(theta)*mO/(mO+mN));

return r;
}

double r3(double rv, double rd, double theta, double mO, double mN){

double r=sqrt((mN*rv/(mO+mN))*(mN*rv/(mO+mN))+rd*rd-2*rv*rd*cos(theta)*mN/(mO+mN));
return r;
}


double S0potential(double rv, double rd, double theta, double masseO, double masseN,const  std::vector<double> & k, const std::vector<double>& requ){
    double rzwo=r2(rv, rd,theta, masseO, masseN);
    double rdrei=r3(rv, rd,theta, masseO, masseN);
    std::vector<double> r={rv,rzwo,rdrei};

    double v=0.0;
    for(int i=0;i<3;i++){
        v=v+0.5*k[i]*(r[i]-requ[i])*(r[i]-requ[i]);
    }
    v=v+k[3]*(r[1]-requ[1])*(r[2]-requ[2]);
    return v;
}

double traegheitstensorinvers(double rv, double rd, double mueNO, double mueDiss){
    double result= (1.0/(mueNO*rv*rv))+(1.0/(mueDiss*rd*rd));
    return result;
}


int main(){
double hquer=1.0;

//Definiere Basisgroessen
int NOAbstandgittergroesse = 24; //24;
int DissKordgittergroesse = 96; //96;
int Winkelkoordgroesse = 60; //60;    
std::vector<int> gittergroessen={NOAbstandgittergroesse,DissKordgittergroesse,Winkelkoordgroesse};
int nhochf=vekeintragsprod(gittergroessen,gittergroessen.size());

//Berechne reduzierte Massen
double masseN=14.003074*1822.888486;
double masseO=15.994915*1822.888;
double masseCl=34.968853*1822.888;

double muev=1/((1.0/masseN)+(1.0/masseO));
double muediss=1/((1.0/(masseN+masseO))+(1.0/masseCl));

//Kraftkonstanten
std::vector<double> k={0.8987,0.0874,0.1137,0.0122};
std::vector<double> requ={2.155,3.729,4.989};
double omega1=sqrt(k[0]/muev);

//Ortsgittergrenzen Fourier
std::vector<double> Fourierortsgrenzen={3.5,8.3};

//Berechne die Tmatrix fuer den NO Abstand in Hermite DVR Basis
//Berechne die Gitterpunkte in dieser Koordinate
matrix<double> Tv=iniT(hquer,omega1,NOAbstandgittergroesse);
matrix<double> NOortsmatrix=inix(hquer,omega1,muev,NOAbstandgittergroesse);


std::vector<double> NOgitterpunkte(NOAbstandgittergroesse);
matrix<double> NODVRBasis(NOAbstandgittergroesse,NOAbstandgittergroesse);
NOortsmatrix.sydiag(NOgitterpunkte,NODVRBasis);
for(int i=0.0;i<NOAbstandgittergroesse;i++){
    NOgitterpunkte[i]=NOgitterpunkte[i]+requ[0];
}
//vekauslesen(NOgitterpunkte,NOgitterpunkte.size());
matrix<double> Tvstrichreel= NODVRBasis.transponiert()*Tv*NODVRBasis;
//Tvstrichreel.auslesen();

matrix<std::complex<double>> Tvstrich(NOAbstandgittergroesse,NOAbstandgittergroesse);
for(int j=0;j<NOAbstandgittergroesse;j++){
    for(int i=0;i<NOAbstandgittergroesse;i++){
        Tvstrich(i,j)={Tvstrichreel(i,j),0.0};
    }
}

//Berechne die Tmatrix fuer die Dissoziationskoordinate und die Gitterpunkte in Fourier Basis
std::vector<double> Dissortsgitter=ortsgitter(hquer,Fourierortsgrenzen,DissKordgittergroesse);
//vekauslesen(Dissortsgitter,Dissortsgitter.size());
matrix<std::complex<double>> Tdiss=fourierbasisT(hquer,muediss,Dissortsgitter,DissKordgittergroesse);
//Tdiss.auslesen();

//Berechne die T Matrix fuer die Winkelkoordinate in der Legendrebasis, berechne die Gitterpunkte. 
//Multipliziere die Winkel-Tmatrix mit den Gitterpunkten der anderen Koordinaten fuer den Traegheitstensorvorfaktor

matrix<double> Twinkel=iniTlegendre(hquer,Winkelkoordgroesse); 
//Twinkel.auslesen();
matrix<double>Winkelortsgitter=inixlegendre(Winkelkoordgroesse);
std::vector<double> Winkelgitterpunkte(Winkelkoordgroesse);
//Winkelortsgitter.auslesen();
matrix<double> LegendreDVRBasis(Winkelkoordgroesse,Winkelkoordgroesse);
Winkelortsgitter.sydiag(Winkelgitterpunkte,LegendreDVRBasis);
std::vector<double> thetagitterpunkte(Winkelkoordgroesse);
/*for(int i=0;i<Winkelkoordgroesse;i++){
    thetagitterpunkte[i]=acos(Winkelgitterpunkte[i]);
}*/
//vekauslesen(Winkelgitterpunkte,Winkelgitterpunkte.size());
matrix<double> Twinkelstrichreel=LegendreDVRBasis.transponiert()*Twinkel*LegendreDVRBasis;
//Twinkelstrichreel.auslesen();

matrix<std::complex<double>> Twinkelstrich(Winkelkoordgroesse,Winkelkoordgroesse);
for(int j=0;j<Winkelkoordgroesse;j++){
    for(int i=0;i<Winkelkoordgroesse;i++){
        Twinkelstrich(i,j)={Twinkelstrichreel(i,j),0.0};
    }
}

std::vector<matrix<std::complex<double>>> Tmatrizen(3,matrix<std::complex<double>>(Winkelkoordgroesse,Winkelkoordgroesse));
Tmatrizen[0]=Tvstrich;
Tmatrizen[1]=Tdiss;
Tmatrizen[2]=Twinkelstrich;

//Benutze die Gitterpunkte aller Dimensionen, um den Potentialvektor aufzustellen
//schreibe einen n^f langen vektor mit den potentialwerten an den gitterpunkten aus
std::vector<double> potwerte (nhochf);
/*std::vector<int> indices(gittergroessen.size());
for(int i=0;i<nhochf;i++){
    indices=indexuesetz(i,gittergroessen);  
    potwerte[i]=S0potential(NOgitterpunkte[indices[0]], Dissortsgitter[indices[1]],std::acos(Winkelgitterpunkte[indices[2]]),masseO, masseN, k, requ);
    //potwerte[i]=S0potential(NOgitterpunkte[0], Dissortsgitter[0],std::acos(Winkelgitterpunkte[0]),masseO, masseN, k, requ);
    //potwerte[i]=0.0;
}*/

for(int l=0;l<gittergroessen[2];l++){
for(int j=0;j<gittergroessen[1];j++){
for(int i=0;i<gittergroessen[0];i++){  
    potwerte[i+gittergroessen[0]*j+gittergroessen[0]*gittergroessen[1]*l]=S0potential(NOgitterpunkte[i], Dissortsgitter[j],std::acos(Winkelgitterpunkte[l]),masseO, masseN, k, requ);
}
}
}


//Berechne den Faktorvektor fuer die Winkelkoordinate
std::vector<double> vorfaktorwinkel(nhochf);
std::vector<double> vorfaktorNO(gittergroessen[1]*gittergroessen[2]);
std::vector<double> vorfaktordiss(gittergroessen[0]*gittergroessen[2]);
vorfaktorwinkel[0]=0.0;
vorfaktorNO[0]=0.0;
vorfaktordiss[0]=0.0;

for (int  j = 0; j < gittergroessen[1]; j++){
    for(int i=0;i<gittergroessen[0];i++){
        for(int k=0;k<gittergroessen[2];k++){
        vorfaktorwinkel[k*gittergroessen[1]*gittergroessen[0]+j*gittergroessen[0]+i]= 0.5* traegheitstensorinvers(NOgitterpunkte[i], Dissortsgitter[j], muev, muediss);
        }
    }
}

//std::cout<<1/vorfaktorwinkel[1]<<"\n";
//std::cout<<1/vorfaktorwinkel[NOAbstandgittergroesse*DissKordgittergroesse]<<"\n"; 
std::vector<std::vector<double>> vorfaktorenvektor(3);
vorfaktorenvektor[0]=vorfaktorNO;
vorfaktorenvektor[1]=vorfaktordiss;
vorfaktorenvektor[2]=vorfaktorwinkel;



//Definiere den Hamiltonoperator
Hamiltonoperator H(Tmatrizen,potwerte,vorfaktorenvektor);

//Erzeuge per Routine zufaelligen normierten Startvektor fuer lanzos verfahren
std::vector<std::complex<double>> psi0=normtestvektor(nhochf);
std::cout<<"Lanczos beginnt \n";
std::cout<<"Sollwert:"<< 1361.74/219474.64 << "\n";
//Gebe den Hamiltonoperator und den Startvektor mit der krylovdimension von 20 an das lanczosverfahren
int krylovdim=60;
std::vector<double> eigenwerte=eigenwertelanczos(H,psi0,krylovdim);

//Erhalte den Grundzustand
std::cout<<"Es folgt der S0-Grundzustand in atomaren Einheiten: \n";
std::cout<<eigenwerte[0]<<"\n";

std::cout<<"Es folgt der S0-Grundzustand Wellenzahlen: \n";
std::cout<<eigenwerte[0]*219474.63<<"\n";










}