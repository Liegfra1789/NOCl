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

int impulsgitter_andere_zaehlweise(int i,std::vector<double> impulsgitter){
 double deltap=impulsgitter[1]-impulsgitter[0];
 int j=abs(impulsgitter[i])/deltap;
 
 if(impulsgitter[i]>0.0){
    j=2*j;
 }else if(impulsgitter[i]<0.0){
    j=2*j-1;
 }
 return j;
}


std::vector<double> produktverteilungNOKoord_Ortsbasis(std::vector<std::complex<double>> psi){
std::vector<double> novector(24);
std::vector<double> novectorbetragsquadrat(24);
for(int i=0;i<24;i++){
    novector[i]=0.0;
    for(int j=0;j<60;j++){
        for(int k=0;k<96;k++){
            novector[i]=novector[i]+abs(psi[i+24*k+24*96*j])*abs(psi[i+24*k+96*24*j]);
        }
    }
}
return novector;
}

std::vector<double> produktverteilungNOKoord_Hermitebasis(std::vector<std::complex<double>> psi, matrix<double> trafomatrix){
std::vector<double> novector(24);
std::vector<double> novectorbetragsquadrat(24);
std::complex<double> summe=0.0;
for(int i=0;i<24;i++){
    novector[i]=0.0;
    for(int j=0;j<60;j++){
        for(int k=0;k<96;k++){
            summe=0.0;
            for(int l=0;l<24;l++){
            summe=summe+trafomatrix(i,l)*psi[l+24*k+96*24*j];    
            }
            novector[i]=novector[i]+abs(summe)*abs(summe);
        }
    }
}
return novector;
}

std::vector<double> produktverteilungDissKoord_Ortsbasis(std::vector<std::complex<double>> psi){
std::vector<double> dissvector(96);
std::vector<double> dissvectorbetragsquadrat(96);
for(int k=0;k<96;k++){
    dissvector[k]=0.0;
    for(int j=0;j<60;j++){
        for(int i=0;i<24;i++){
            dissvector[k]=dissvector[k]+abs(psi[i+24*k+96*24*j])*abs(psi[i+24*k+96*24*j]);
        }
    }
}
return dissvector;
}


std::vector<double> produktverteilungDissKoord_Impulsbasis(std::vector<std::complex<double>> psi,matrix<std::complex<double>> trafomatrix){
std::vector<double> dissvector(96);
std::vector<double> dissvectorbetragsquadrat(96);
std::complex<double> summe=0.0;
for(int k=0;k<96;k++){
    dissvector[k]=0.0;
    for(int j=0;j<60;j++){
        for(int i=0;i<24;i++){
             summe=0.0;
            for(int l=0;l<96;l++){
            summe=summe+trafomatrix(k,l)*psi[i+24*l+96*24*j];    
            }
            dissvector[k]=dissvector[k]+abs(summe)*abs(summe);
            
        }
    }
}
return dissvector;
}

std::vector<double> produktverteilungwinkelKoord_Ortsbasis(std::vector<std::complex<double>> psi){
std::vector<double> winkelvector(60);
std::vector<double> winkelvectorbetragsquadrat(60);
for(int j=0;j<60;j++){
    winkelvector[j]=0.0;
    for(int i=0;i<24;i++){
        for(int k=0;k<96;k++){
            winkelvector[j]=winkelvector[j]+abs(psi[i+24*k+96*24*j])*abs(psi[i+24*k+96*24*j]);
        }
    }
}
return winkelvector;
}

std::vector<double> produktverteilungwinkelKoord_Legendrebasis(std::vector<std::complex<double>> psi, matrix<double> trafomatrix){
std::vector<double> winkelvector(60);
std::vector<double> winkelvectorbetragsquadrat(60);
std::complex<double> summe=0.0;
for(int j=0;j<60;j++){
    winkelvector[j]=0.0;
    for(int i=0;i<24;i++){
        for(int k=0;k<96;k++){
             summe=0.0;
            for(int l=0;l<60;l++){
            summe=summe+trafomatrix(j,l)*psi[i+24*k+96*24*l];    
            }
            winkelvector[j]=winkelvector[j]+abs(summe)*abs(summe);
        }
    }
}
return winkelvector;
}



std::vector<double> betragsquadrat_vektor(const std::vector<std::complex<double>>& vector){
    std::vector<double> result(vector.size());
   for(int i=0;i<vector.size();i++){
    result[i]=abs(vector[i])*abs(vector[i]);
   }
   return result;
}

int main(){
double hquer=1.0;
int NOAbstandgittergroesse = 24; //24;
int DissKordgittergroesse = 96; //96;
int Winkelkoordgroesse = 60; //60;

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

//Lese zunaechst Dateien ein, die die Grundzustandswellenfunktion und die zuletzt propagierte Wellenfunktion enthalten
std::string grund="grundzustandswellenfunktion.dat"; //{"/home/lorenz/..."};
std::ifstream cin;
cin.open(grund);
std::vector<std::complex<double>> psi0(24*96*60);
for(size_t i = 0UL; i < 24*96*60UL; ++i){
    cin >> psi0[i];
}
cin.close();

std::string psitende="psi_von_Tende.dat"; //{"/home/lorenz/..."};
std::ifstream cine;
cine.open(psitende);
std::vector<std::complex<double>> psit(24*96*60);
for(size_t i = 0UL; i < 24*96*60UL; ++i){
    cine >> psit[i];
}
cine.close();


//Berechne nun fuer jeden Freiheitsgrad die sogennante Produktverteilung. Damit ist gemeint wie haeufig insgesamt eine Basisfunktion in einem Freiheitsgrad in der 
// jeweiligen Wellenfunktion vorkommt

//Zunaechst fuer die NO-Abstandskoordinate in der DVR/Ortsbasis
std::vector<double> novector_t0_bq=produktverteilungNOKoord_Ortsbasis(psi0);
std::vector<double> novector_tende_bq=produktverteilungNOKoord_Ortsbasis(psit);

//Berechne die Tmatrix fuer den NO Abstand in Hermite DVR Basis
//Berechne die Gitterpunkte in dieser Koordinate
matrix<double> Tv=iniT(hquer,omega1,NOAbstandgittergroesse);
matrix<double> NOortsmatrix=inix(hquer,omega1,muev,NOAbstandgittergroesse);


std::vector<double> NOgitterpunkte(NOAbstandgittergroesse);
matrix<double> NODVRBasis(NOAbstandgittergroesse,NOAbstandgittergroesse);
NOortsmatrix.sydiag(NOgitterpunkte,NODVRBasis);

std::vector<double> novector_t0_HOeigen_bq=produktverteilungNOKoord_Hermitebasis(psi0,NODVRBasis);
std::vector<double> novector_tende_HOeigen_bq=produktverteilungNOKoord_Hermitebasis(psit,NODVRBasis);
//--------------------------------------------------------------------------------------------
//Wiederhole diesen Schritt nun auch fuer die anderen Freiheitsgrade

//Dissoziationskoordinate
std::vector<double> dissvector_t0_bq=produktverteilungDissKoord_Ortsbasis(psi0);
std::vector<double> dissvector_tende_bq=produktverteilungDissKoord_Ortsbasis(psit);

//Berechne die Tmatrix fuer den NO Abstand in Hermite DVR Basis
//Berechne die Gitterpunkte in dieser Koordinate
//Ortsgittergrenzen Fourier
std::vector<double> Fourierortsgrenzen={3.5,8.3};
std::vector<double> Dissortsgitter=ortsgitter(hquer,Fourierortsgrenzen,DissKordgittergroesse);

    double deltax=Dissortsgitter[1]-Dissortsgitter[0];    
    //Berechne nun die Impulsgitterpunkte, einer ist dabei der Nullimpuls
    std::vector<double> impulsgitter(DissKordgittergroesse);
    std::vector<double> impulsgrenzen(2);
    double deltap=(std::acos(-1)*hquer)/(deltax*DissKordgittergroesse);
    //double deltap=(6.62607015*(1e-34))/deltax;
    //double deltap=(4.135667696*(1e-15))/deltax;
    
    /*
    int mstrich=static_cast<int>((DissKordgittergroesse-1)/2);
    impulsgrenzen[0]=0.0-deltap*mstrich;
    for(int i=0;i<DissKordgittergroesse;i++){
        impulsgitter[i]=impulsgrenzen[0]+deltap*i;
    }
    */

    impulsgrenzen[0]=-DissKordgittergroesse*deltap;
     for(int i=0;i<DissKordgittergroesse;i++){
       impulsgitter[i]=impulsgrenzen[0]+2*deltap*i;
    }


    matrix<std::complex<double>> U(DissKordgittergroesse,DissKordgittergroesse);
        std::complex<double> eintrag;    
    for(int j=0;j<DissKordgittergroesse;j++){
            for(int i=0;i<DissKordgittergroesse;i++){
                eintrag={std::cos((-1/hquer)*(impulsgitter[j]*Dissortsgitter[i])),std::sin((1.0/hquer)*impulsgitter[j]*Dissortsgitter[i])};
                U(i,j)=eintrag/sqrt(DissKordgittergroesse);
            }
        }


matrix<std::complex<double>> T(DissKordgittergroesse,DissKordgittergroesse);
for(int j=0;j<DissKordgittergroesse;j++){
    for(int i=0;i<DissKordgittergroesse;i++){
        T(i,j)=d(i,j)*std::complex{std::pow(-1.0,(j+1)),0.0};
    }
}

//U=T*U;
//transformiere diesen Vektor nun in die Impulsbasis
std::vector<double> dissvector_t0_Impulsbasis_bq=produktverteilungDissKoord_Impulsbasis(psi0,U.adjungiert());
std::vector<double> dissvector_tende_Impulsbasis_bq=produktverteilungDissKoord_Impulsbasis(psit,U.adjungiert());


//std::vector<double> dissvector_t0_Impulsbasis_bq=betragsquadrat_vektor(dissvector_t0_Impulsbasis);
//std::vector<double> dissvector_tende_Impulsbasis_bq=betragsquadrat_vektor(dissvector_tende_Impulsbasis);

//--------------------------------------------------------------------------------------------
//Winkelkoordinate
std::vector<double> winkelvector_t0_bq=produktverteilungwinkelKoord_Ortsbasis(psi0);
std::vector<double> winkelvector_tende_bq=produktverteilungwinkelKoord_Ortsbasis(psit);

//std::vector<double> winkelvector_t0_bq=betragsquadrat_vektor(winkelvector_t0);
//std::vector<double> winkelvector_tende_bq=betragsquadrat_vektor(winkelvector_tende);

//Berechne die Tmatrix fuer den Winkel in Legendre DVR Basis
//Berechne die Gitterpunkte in dieser Koordinate
matrix<double>Winkelortsgitter=inixlegendre(Winkelkoordgroesse);
std::vector<double> Winkelgitterpunkte(Winkelkoordgroesse);
//Winkelortsgitter.auslesen();
matrix<double> LegendreDVRBasis(Winkelkoordgroesse,Winkelkoordgroesse);
Winkelortsgitter.sydiag(Winkelgitterpunkte,LegendreDVRBasis);
//transformiere diesen Vektor nun in die HO-Eigenfunktionsbasis
matrix<std::complex<double>> LegendreDVRBasis_complex=LegendreDVRBasis.als_complex();

//std::vector<double> winkelvector_t0_Legendrebasis=LegendreDVRBasis_complex.adjungiert()*winkelvector_t0;
//sstd::vector<double> winkelvector_tende_Legendrebasis=LegendreDVRBasis_complex.adjungiert()*winkelvector_tende;

std::vector<double> winkelvector_t0_Legendrebasis_bq=produktverteilungwinkelKoord_Legendrebasis(psi0,LegendreDVRBasis);
std::vector<double> winkelvector_tende_Legendrebasis_bq=produktverteilungwinkelKoord_Legendrebasis(psit,LegendreDVRBasis);


//--------------------------------------------------------------------------------------------
//Erstelle nun Files, um die Haeufigkeit der Basisfunktionen graphisch darzustellen 
//string_literal a= "Produktverteilung_NOAbstandskoord_Ortsbasis.dat";
std::ofstream datei0("Produktverteilung_NOAbstandskoord_Ortsbasis.dat");
datei0 << std::fixed << std::setprecision(10);
//std::fixed gibt doubles in dezimaldarstellung aus, setprrecision gibt an, wieviele nachkommastellen

for(int i=0;i<24;i++){
    datei0 << i << ' ' << novector_t0_bq[i] << ' ' << novector_tende_bq[i]<<"\n";
}

datei0.close();

std::ofstream datei1("Produktverteilung_NOAbstandskoord_HObasis.dat");
datei1 << std::fixed << std::setprecision(10);
//std::fixed gibt doubles in dezimaldarstellung aus, setprrecision gibt an, wieviele nachkommastellen

for(int i=0;i<24;i++){
    datei1 << i << ' ' << novector_t0_HOeigen_bq[i] << ' ' << novector_tende_HOeigen_bq[i]<<"\n";
}

datei1.close();


std::ofstream datei2("Produktverteilung_DissAbstandskoord_ortsbasis.dat");
datei2 << std::fixed << std::setprecision(10);
//std::fixed gibt doubles in dezimaldarstellung aus, setprrecision gibt an, wieviele nachkommastellen

for(int i=0;i<96;i++){
    datei2 << i << ' ' << dissvector_t0_bq[i] << ' ' << dissvector_tende_bq[i]<<"\n";
}

datei2.close();

//Hier wird das Impulsgitter nach Betrag gezaehlt
/*
std::vector<double> dissvector_t0_Impulsbasis_bq_umsortiert(96);
std::vector<double> dissvector_tende_Impulsbasis_bq_umsortiert(96);

for(int i=0;i<96;i++){

  for(int j=0;j<96;j++){ 
  if((impulsgitter_andere_zaehlweise(j,impulsgitter))==i){   
  dissvector_t0_Impulsbasis_bq_umsortiert[i]= dissvector_t0_Impulsbasis_bq[j];
  dissvector_tende_Impulsbasis_bq_umsortiert[i]= dissvector_tende_Impulsbasis_bq[j];
  }  
}
}
*/
std::ofstream datei3("Produktverteilung_DissAbstandskoord_impulsbasis1.dat");
datei3 << std::fixed << std::setprecision(10);
//std::fixed gibt doubles in dezimaldarstellung aus, setprrecision gibt an, wieviele nachkommastellen

for(int i=0;i<96;i++){
    datei3 << impulsgitter[i] << ' ' <<  dissvector_t0_Impulsbasis_bq[i] << ' ' << dissvector_tende_Impulsbasis_bq[i]<<"\n";
}

datei3.close();

std::ofstream datei4("Produktverteilung_Winkelkoord_ortsbasis.dat");
datei4 << std::fixed << std::setprecision(10);
//std::fixed gibt doubles in dezimaldarstellung aus, setprrecision gibt an, wieviele nachkommastellen

for(int i=0;i<60;i++){
    datei4 << i << ' ' << winkelvector_t0_bq[i] << ' ' << winkelvector_tende_bq[i]<<"\n";
}

datei4.close();

std::ofstream datei5("Produktverteilung_Winkelkoord_legendrebasis.dat");
datei5 << std::fixed << std::setprecision(10);
//std::fixed gibt doubles in dezimaldarstellung aus, setprrecision gibt an, wieviele nachkommastellen

for(int i=0;i<60;i++){
    datei5 << i << ' ' << winkelvector_t0_Legendrebasis_bq[i] << ' ' << winkelvector_tende_Legendrebasis_bq[i]<<"\n";
}

datei5.close();

std::cout<<"Programm zuende"<<"\n";




}