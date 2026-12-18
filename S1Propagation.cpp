#include <iostream>
#include <cmath>
#include <vector>
#include "matrixclass.h"
#include "functions.h"
#include "hamiltonopclass.h"
#include <random>
#include <fstream>
#include <iomanip>

//S0 Potentialroutinen:
//----------------------------------------------------------------------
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
//-----------------------------------------------------------------------






//S1 Potentialroutinen
//-----------------------------------------------------------------------
double qd(double rd, double equd){
    double qd=1-std::exp(-1.5*(rd-equd));
    return qd;
}

double qv(double rv, double equv){
    double qv=rv-equv;
    return qv;
}

double qtheta(double theta, double equtheta){
    double qtheta=std::exp(-1.1*std::cos(theta))-std::exp(-1.1*std::cos(equtheta));
    return qtheta;
}

double hochi(double eintrag, int i){
    double result=1.0;
    for(int k=1;k<i+1;k++){
        result=result*eintrag;
    }
    return result;

}
std::vector<double> alpha={0.0,0.0,0.6816,-0.9123,0.4115};
std::vector<double> equkoordwerte={2.136,4.315,127.4*2*std::acos(-1.0)/360};
std::vector<int>tensordims={7,5};
std::vector<double> ctensor={0.0384816,0.0247875,0.0270933,0.00126791,0.00541285,0.0313629,0.0172449,
                            0.00834237,0.00398713,0.00783319,0.0294887,-0.0154387,-0.0621984,-0.0337951,
                            0.00161625,-0.00015633,-0.0189982,-0.00753297,0.00383665,-0.00758225,-0.00904493,
                            -0.0010101,0.000619148,-0.0149812,-0.0199722,0.00873013,0.0376118,0.0221523,
                            -0.0003689,0.000164037,-0.00331809,-0.00567787,0.00268662,0.0134483,0.0084585,
                            -0.0558666,-0.0276576,0.0934932,-0.0295638,-0.15436,0.0796119,0.135121,
                            0.0582169,0.0384404,0.078114,0.185556,-0.0641656,-0.175976,-0.0104994,
                            0.052285,0.0472724,-0.216008,-0.147775,0.349283,0.28458,0.00384449,
                            0.0212609,0.0290597,-0.109124,0.0310445,0.262513,-0.250653,-0.369466,
                            0.00334178,0.0039061,-0.0110452,0.0582029,0.0679524,-0.16459,-0.165337,
                            -0.163186,-0.180535,0.04692,0.471673,0.403267,-0.718071,-0.761199,
                            -0.0290674,-0.0136172,-0.108952,-1.68269,-1.2673,3.17648,2.92793,
                            0.121228,0.202308,0.483613,1.29095,-0.174483,-2.4605,-1.36597,
                            0.107233,0.115213,-0.366102,0.812662,1.76038,-1.19665,-1.77392,
                            0.0232767,0.0304932,-0.19455,-0.0307517,0.539365,0.120203,-0.251289,
                            0.0838975,0.198853,-0.0994766,-0.822409,-0.586006,1.17402,1.17378,
                            -0.182047,-0.245637,0.130396,2.85439,2.44277,-5.36406,-5.22806,
                            -0.227493,-0.470604,-0.670555,-1.66997,0.268677,3.71822,2.10678,
                            -0.13635,-0.193843,0.626076,-1.55192,-3.22512,3.03851,4.01364,
                            -0.0262554,-0.0391291,0.312858,-0.122063,-1.03112,0.28978,0.878604};




double S1potential(double rv, double rd, double theta){
double summand1=0.0;
for(int i=2;i<5;i++){
    summand1=summand1+alpha[i]*hochi(qv(rv,equkoordwerte[0]),i);
}

double summand2=0.0;
for(int i=0;i<4;i++){
    for(int j=0;j<5;j++){
        for(int k=0;k<7;k++){
            summand2=summand2+dreiindizetensorzugriff(k,j,i,tensordims,ctensor)*hochi(qv(rv,equkoordwerte[0]),i)*hochi(qd(rd,equkoordwerte[1]),j)*hochi(qtheta(theta,equkoordwerte[2]),k);
        }
    }
}
double V=summand1+(1-qd(rd,equkoordwerte[1]))*summand2;
return V;
}





//--------------------------------------------------------------------------



//kinetischer Winkelenergieoperatorvorfaktorroutine
//-----------------------------------------------------------
double traegheitstensorinvers(double rv, double rd, double mueNO, double mueDiss){
    double result= (1.0/(mueNO*rv*rv))+(1.0/(mueDiss*rd*rd));
    return result;
}
//------------------------------------------------------------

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
std::vector<std::complex<double>> grundzustandwellenfunktion=grundzustandspsilanczos(H,psi0,krylovdim);

std::ofstream datei0("grundzustandswellenfunktion.dat");
datei0 << std::fixed << std::setprecision(10);
//std::fixed gibt doubles in dezimaldarstellung aus, setprrecision gibt an, wieviele nachkommastellen

for(int i=0;i<grundzustandwellenfunktion.size();i++){
    datei0 << grundzustandwellenfunktion[i] <<"\n";
}

datei0.close();
/*
for(int k=0;k<gittergroessen[2];k++){
for(int j=0;j<gittergroessen[1];j++){
for(int i=0;i<gittergroessen[0];i++){
if(std::abs(grundzustandwellenfunktion[i+gittergroessen[0]*j+gittergroessen[0]*gittergroessen[1]*k])>=0.01){
    std::cout<<grundzustandwellenfunktion[i+gittergroessen[0]*j+gittergroessen[0]*gittergroessen[1]*k]<<std::setw(10)<<"i Wert:"<<i<<std::setw(10)<<"j Wert:"<< j<<std::setw(10)<<"k Wert:"<< k<< "\n";
}
}
}
}
*/


//Definiere Potentialvektor auf der S1-Flaeche
std::vector<double> S1potwerte(nhochf);
for(int l=0;l<gittergroessen[2];l++){
for(int j=0;j<gittergroessen[1];j++){
for(int i=0;i<gittergroessen[0];i++){  
    S1potwerte[i+gittergroessen[0]*j+gittergroessen[0]*gittergroessen[1]*l]=S1potential(NOgitterpunkte[i], Dissortsgitter[j],std::acos(Winkelgitterpunkte[l]));
}
}
}


//Definiere neuen Hamilton auf der S1-Potflaeche
Hamiltonoperator Hstrich(Tmatrizen,S1potwerte,vorfaktorenvektor);
//std::complex<double> erwartungswert= skalarprodukt(grundzustandwellenfunktion,Hstrich*grundzustandwellenfunktion);
//std::cout<<"Energierwartungswert auf der S1-Flaeche fuer die Grundzustandswellenfunktion von S0 ist:\n"<<erwartungswert<<"\n";

double gesamtdeltat=1984.41960;
int zeitpunktsanzahl=2000;
double startzeitschritt=0.1;

std::vector<double> zeitgitterpunkte = zeitgitter(gesamtdeltat, zeitpunktsanzahl);
std::vector<std::complex<double>> autokorrelationsvektor=zeitpropagationsroutine (Hstrich, grundzustandwellenfunktion,10, hquer,zeitgitterpunkte,startzeitschritt); 

//Erstelle Datei in der in zwei Spalten die Zeit und der Betrag der Autokorrelation aufgefuehrt sind
std::cout<<"test3000"<<std::endl;
std::ofstream datei("zeit_autokorrelationsbetrag1.dat");
datei << std::fixed << std::setprecision(3);
//std::fixed gibt doubles in dezimaldarstellung aus, setprrecision gibt an, wieviele nachkommastellen

for(int i=0;i<zeitpunktsanzahl;i++){
    datei << (zeitgitterpunkte[i]/41.3410751207) << "  "<<abs(autokorrelationsvektor[i]) <<"\n";
}

datei.close();

std::ofstream datei2("autokorrelation1.dat");
datei2 << std::fixed << std::setprecision(10);
//std::fixed gibt doubles in dezimaldarstellung aus, setprrecision gibt an, wieviele nachkommastellen

for(int i=0;i<zeitpunktsanzahl;i++){
    datei2 << autokorrelationsvektor[i] <<"\n";
}

datei2.close();
std::vector<double> frequenzgrenzen={0.7*0.0367493,1.7*0.0367493};
//Berechne aus dem Autokorrelationsvektor und dem Zeitgitter ueber eine Fourirertransformation den Absorptionskoeffizienten als Funktion der Frequenz omega, die routine erstellt auch eine datei
std::vector<double> sigma=absorptionskoeff_berechnen_aus_autokorrelation(zeitgitterpunkte,autokorrelationsvektor, frequenzgrenzen,hquer);


/*
std::string filename{"/home/lorenz/..."};
std::ifstream cin;
cin.open(filename);
std::vector<double> d(2000UL),e(20000UL);
for(size_t i = 0UL; i < 20000UL; ++i){
    cin >> d[i];
    cin >>e[i];
}
cin.close();

*/




}