#include<iostream>
#include<vector>
#include<cmath>
#include "functions.h"


double d(int i, int j){ 
    double c ;
    if(i==j){
        return c=1.0 ;
    }else{
        return c=0.0 ; 
    }
    } 


double potential(double omega, double mass, double x){
    double V= 0.5*mass*omega*omega*x*x ;
    return V;
    }


std::vector<int> indexuesetz(int i,std::vector<int> basisgroessen){

    int f= basisgroessen.size();
    std::vector<int> indices(f);
    int r=i;
    for(int x=0;x<f;x++){
        indices[x] = r % basisgroessen[x];
        r = r / basisgroessen[x];
    }
    return indices;
}


int indexruecksetz(std::vector<int> Multiindextupel,std::vector<int> basisgroessen){
    int f= Multiindextupel.size(); //Anzahl der Freiheitsgrade
    int summe=0;
    for(int i=0;i<f;i++){
        summe=summe+Multiindextupel[i]*vekeintragsprod(basisgroessen,i);
    }
    return summe;
}    

//--------------------------------------------------
int vekeintragsprod(const std::vector<int>& vektor,int n){ //multipliziert die ersten n einträge auf NICHT bis einschließlich zum eintrag n
    int result=1;
    for(int i=0;i<n;i++){
        result=result*vektor[i];
    }
return result;
}

int vekeintragsprodauswahl(const std::vector<int>& vektor, int m, int n){
    int result=1;
     for(int i=m;i<n;i++){
        result=result*vektor[i];
    }
return result;
}





//---------------------------------------


std::vector<double> skalarvektor(double skalar, std::vector<double> vektor){
    int n=vektor.size();
    for(int i=0;i<n;i++){
        vektor[i]=skalar*vektor[i];
    }
    return vektor;
}

std::vector<double> summe(std::vector<double> a,std::vector<double> b){
    if(a.size()!=b.size()){
        throw std::invalid_argument("Vektorsumme nicht definiert fuer Vektoren mit ungleich vielen Komponenten.");
    }
    int n=a.size();
    std::vector<double> c(n);
    for(int i=0;i<n;i++){
        c[i]=a[i]+b[i];
    }
    return c;
}

 std::vector<std::complex<double>> normtestvektor(int nhochf){
        std::vector<std::complex<double>> testvektor(nhochf);
        for(int i=0;i<nhochf;i++){
        std::mt19937 endschinn(i);
        std::uniform_real_distribution<double> lol(0.0,1.0);
        testvektor[i]={lol(endschinn),lol(endschinn)};
        }
    for(int i=0;i<nhochf;i++){
    std::mt19937 endschinn(i);
    std::uniform_real_distribution<double> lol(0.0,1.0);
    testvektor[i].imag(lol(endschinn));
    }
    std::vector<std::complex<double>> psi0=normvek(testvektor);
    return psi0;
    }
   

   