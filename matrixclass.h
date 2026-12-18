#ifndef matrixclass
#define matrixclass

#include <iostream>
#include <cmath>
#include <vector>
#include "functions.h"
#include <complex>
#include <algorithm>
#include <iomanip>



extern "C" void dgeev_(char* jobvl, char* jobvr, int* n, double* a, int* lda,
                       double* wr, double* wi, double* vl, int* ldvl,
                       double* vr, int* ldvr, double* work, int* lwork, int* info);

extern "C" void dsyev_(char* jobvl, char* uplo, int* n, double* a, int* lda,
                       double* w, double* work, int* lwork, int* info);                       

extern "C" void zheev_(char* jobz, char* uplo, int* n, std::complex<double>* a, int* lda,
                       double* w, std::complex<double>* work, int* lwork, double* rwork, int* info);                         
   
template<typename T>   

class matrix{
public:    
matrix(int Zeilenzahl, int Spaltenzahl, std::vector<T> eintragsvektor)
    : n_(Zeilenzahl), m_(Spaltenzahl), vekm_(eintragsvektor)
{}

matrix(int Zeilenzahl, int Spaltenzahl)
    : n_(Zeilenzahl), m_(Spaltenzahl)
{
    vekm_.resize(Zeilenzahl * Spaltenzahl);
}


//Zugriffmemberfunktionen
T& operator() (int i, int j){
        return vekm_[j*n_+i];
    }

const T&operator() (int i, int j) const{
        return vekm_[j*n_+i];
    }

T eraus(int i, int j) const{
        return vekm_[j*n_+i];
    }

void erein(int i, int j, T eintrag){
        vekm_[j*n_+i]= eintrag ;  

    }

 int  size(){        
    int a=vekm_.size();
    return a;
     }
    
int quadsize(){
if(n_!=m_){
 throw std::invalid_argument("Matrix nicht quadratisch");
}else{
return n_;
}
}     
//-------------------------------------
//Aus-/Eingabememberfunktionen:

void einlesen(){
    std::cout<< "Gebe die Eintrage der Matrix Spaltenweise ein, bei komplexen Eintraegen zuerst den Real, dann den Imaginaerteil. \n";
    if constexpr(std::is_same_v<T,double>){
        double eintrag;
        for(int i=0;i<n_*m_;i++){
            std::cin>>eintrag;    
        vekm_[i]=eintrag;
        }
    }else if constexpr(std::is_same_v<T,std::complex<double>>){
        double a,b;
        for(int i=0;i<n_*m_;i++){
            std::cin>>a;
            std::cin>>b;
        vekm_[i]=T{a,b};
        }
    }
    }

void auslesen() const{
    if constexpr(std::is_same_v<T,double>){
        for(int i=0;i<n_;i++){
            for(int j=0;j<m_;j++){
                if(j==0){
                    std::cout<<std::setw(10)<<vekm_[j*n_+i];    
                }else{    
                    std::cout <<std::setw(12)<< vekm_[j*n_+i];     
        
                }
            }
        std::cout<<"\n";}
    std::cout << "\n \n";
    }else if constexpr(std::is_same_v<T,std::complex<double>>){
        for(int i=0;i<n_;i++){
            for(int j=0;j<m_;j++){
                if(j==0){
                    std::cout<<std::setw(10)<<Real(vekm_[j*n_+i])<<"+ i"<<Imag(vekm_[j*n_+i]);    
                }else{    
                    std::cout <<std::setw(12)<<Real(vekm_[j*n_+i])<<"+ i"<<Imag(vekm_[j*n_+i]);     
        
                }
            }
            std::cout<<"\n";
        }
        std::cout << "\n \n";     
    }
}
 void cvekauslesen() const{
                for(int i=0;i<n_/2;i++){
                    std::cout << "Re: " << vekm_[i] <<" + Im: " << vekm_[n_/2+i] << "\n" ;
                }

    }     
//--------------------------------------------------------
//Matrixverknüpfungenmemberfunktionen

//In Klammern steht hier das Element NACH dem Operatorsymbol, mit dem ersten wird die Klasse aufgrufne
matrix operator + (const matrix& B){ 
      if((n_ != B.n_)||(m_ != B.m_)){
        // std::cout<< "Matrixsumme nicht definiert.\n" ; 
      }else{
       std::vector<T> resultvkm(n_*m_) ;
       for(int j=0;j<m_;j++){
            for(int i=0;i<n_;i++){
                resultvkm[j*n_+i]=vekm_[j*n_+i]+B.vekm_[j*n_+i] ;
            }
       }
       matrix  C (n_,m_,resultvkm) ;
       return C ; 
      }
    }
      
matrix operator * (const matrix& B){
        if(m_==B.n_){
        std::vector<T> prodvek(n_*B.m_);
            for(int j=0;j<B.m_;j++){
                for(int i=0;i<n_;i++){
                T spaltenzeilenprodukt = 0.0; 
                    for(int k=0;k<m_;k++){
                        spaltenzeilenprodukt= eraus(i,k)*B.eraus(k,j)+ spaltenzeilenprodukt ;
                    }
                prodvek[j*n_+i]=spaltenzeilenprodukt ;
                }   
            }
        matrix<T>  C (n_,B.m_,prodvek) ;
        return C ; 
        }else{
        // std::cout << "Matrixprodukt nicht definiert. \n" ;     
        } 
    }

std::vector<T>operator*(const std::vector<T>& b)const{
    if(m_==b.size()){
        std::vector<T> prodvek(n_);
            
                for(int i=0;i<n_;i++){
                T spaltenzeilenprodukt = 0.0; 
                    for(int k=0;k<m_;k++){
                        spaltenzeilenprodukt= eraus(i,k)*b[k]+ spaltenzeilenprodukt ;
                    }
                prodvek[i]=spaltenzeilenprodukt ;
                }   
        return prodvek; 
        }else{
         std::invalid_argument("Matrixprodukt nicht definiert. \n") ;     
        } 
}    
/*
    matrix operator * (const matrix& B){
        if(m_==B.n_){
        std::vector<T> prodvek(n_*B.m_);
            for(int j=0;j<B.m_;j++){
                for(int i=0;i<n_;i++){
                T spaltenzeilenprodukt = 0.0; 
                    for(int k=0;k<m_;k++){
                        spaltenzeilenprodukt= eraus(i,k)*B.eraus(k,j)+ spaltenzeilenprodukt ;
                    }
                prodvek[j*n_+i]=spaltenzeilenprodukt ;
                }   
            }
        matrix<T> C (n_,B.m_,prodvek) ;
        return C ; 
        }else{
        // std::cout << "Matrixprodukt nicht definiert. \n" ;     
        } 
    }

    matrix<std::complex<double>> operator * (const matrix<std::complex<double>>& B){
        if(m_==B.n_){
        std::vector<std::complex<double>> prodvek(n_*B.m_);
            for(int j=0;j<B.m_;j++){
                for(int i=0;i<n_;i++){
                T spaltenzeilenprodukt = 0.0; 
                    for(int k=0;k<m_;k++){
                        spaltenzeilenprodukt= eraus(i,k)*B.eraus(k,j)+ spaltenzeilenprodukt ;
                    }
                prodvek[j*n_+i]=spaltenzeilenprodukt ;
                }   
            }
        matrix<std::complex<double>>  C (n_,B.m_,prodvek) ;
        return C ; 
        }else{
        // std::cout << "Matrixprodukt nicht definiert. \n" ;     
        } 
    }*/
    
//-------------------------------------------------------
//Matrixabbildungen/-operationenmemberfunktionen   
//Transpnieren einer Matrix

matrix<double> transponiert(){
int n=n_;
std::vector<T> vekmtrans(n*n);
matrix<double> At(n,n,vekmtrans);
for(int j=0;j<n_;j++){
    for(int i=0;i<n_;i++){
    At(i,j)=vekm_[i*n_+j];
    }
}
    return At;
}

matrix<std::complex<double>> adjungiert(){
int n=n_;
std::vector<T> vekmtrans(n*n);
matrix<std::complex<double>> At(n,n,vekmtrans);
for(int j=0;j<n_;j++){
    for(int i=0;i<n_;i++){
    At(i,j)=std::conj(vekm_[i*n_+j]);
    }
}
    return At;
}

matrix<std::complex<double>> als_complex(){
int n=n_;
std::vector<std::complex<double>> vekmcomplex(n*n);
matrix<std::complex<double>> A_complex(n,n,vekmcomplex);
for(int j=0;j<n_;j++){
    for(int i=0;i<n_;i++){
    A_complex(i,j)=std::complex{(vekm_[i*n_+j]),0.0};
    }
}
    return A_complex;

}



//Wrapper zur Diagonalisierung einer allgemeinen reelbesetzen Matrix:
std::vector<double> aldiag(int z){
    
    std::vector<double> a =vekm_;
    std::vector<double> wr(n_), wi(n_);
    std::vector<double> vl(1);
    std::vector<double> vr(n_*n_);
    char jobvl = 'N' ;
    char jobvr = 'V';
    int lwork = -1;
    int info;
    int lda=n_ ;
    int ldvl=1 ;
    int ldvr=n_ ;
    int n=n_;

    //Ermittle zunächst Groesse des Arbeitsspeicher
    double wkst;
    dgeev_(&jobvl, &jobvr, &n, a.data(), &lda, wr.data(), wi.data(),
        vl.data(), &ldvl, vr.data(), &ldvr, &wkst, &lwork, &info);
    
    if (info != 0) {
        std::cout << "dgeev fehlgeschlagen, info = " << info << "\n";
        return {};
    }
    
    //Auf wkst ist nun Grösse des benötigten Arbeitsspeicher
    lwork= static_cast<int>(wkst);
    std::vector<double> work(lwork);
    dgeev_(&jobvl, &jobvr, &n, a.data(), &lda, wr.data(), wi.data(),
        vl.data(), &ldvl, vr.data(), &ldvr, work.data(), &lwork, &info);
                    
    //Definiere Rückgabegrößen
    std::vector<double>eigwert(n*n);
    for(int i=0;i<n;i++){
        eigwert[i]=wr[i];
    }
    for(int i=0;i<n;i++){
        eigwert[n+i]=wi[i];
    }
                    
                    
    //Gebe abhängig von Int-Eingabe unterschiedlichen Vektorzurück
    if(z==0){
        return eigwert;
    }else if(z==1){
        return vr;
    }else{
    std::vector<double>eigwertvek= eigwert ;
    for(int i=0;i<n*n;i++){
        eigwertvek.push_back(vr[i]);
    }
    return eigwertvek;
    }
}

//Diagonaliesierungswrapper für symmetrische Matrizen:

void sydiag(std::vector<double>& ew, matrix& EV){
    std::vector<double> a= vekm_;
    std::vector<double> w(n_);
    std::vector<double> vl(1);
    std::vector<double> vr(n_*n_);
    char jobvl = 'V' ;
    char uplo = 'U';
    int n=n_;
    int lda=n_ ;
    int lwork = -1;
    int info;


    //Ermittle zunächst Groesse des Arbeitsspeicher
        std::vector<double> wstrg(1);
        dsyev_(&jobvl, &uplo, &n, a.data(), &lda, w.data(),wstrg.data(),&lwork,&info);
        if (info != 0) {
            std::cout << "dsyev fehlgeschlagen, info = " << info << "\n";
        }
    //Auf wstrg ist nun Grösse des benötigten Arbeitsspeicher
        lwork= static_cast<int>(wstrg[0]);
        std::vector<double> work(lwork);
        dsyev_(&jobvl, &uplo, &n, a.data(), &lda, w.data(),work.data(),&lwork,&info);
        if (info != 0) {
            std::cout << "dsyev fehlgeschlagen, info = " << info << "\n";
        }
    //Schreibe Groessen um
        int m=n_;
        ew = w;
        EV=matrix(m,m,a);
}

void hermdiag(std::vector<double>& ew, matrix<std::complex<double>>& EV){
    std::vector<std::complex<double>> a= vekm_;
    std::vector<double> w(n_);
    std::vector<double> vl(1);
    std::vector<double> vr(n_*n_);
    char jobz = 'V' ;
    char uplo = 'U';
    int n=n_;
    int lda=n_ ;
    int lwork = -1;
    int info;

    //Setze Groesse des reelen Arbeitsspeicher 
    std::vector<double> rwork(std::max(1,3*n-2));

    //Ermittle zunächst Groesse des allgemeinen Arbeitsspeicher work(mit komplexen Werten)
        std::vector<std::complex<double>> wstrg(1);
        //dsyev_(&jobvl, &uplo, &n, a.data(), &lda, w.data(),wstrg.data(),&lwork,&info);
        zheev_(&jobz, &uplo, &n, a.data(),&lda, w.data(), wstrg.data(), & lwork, rwork.data(),& info);
        if (info != 0) {
            std::cout << "zheev fehlgeschlagen, info = " << info << "\n";
        }
    //Auf wstrg ist nun Grösse des benötigten Arbeitsspeicher
        lwork= wstrg[0].real();
        std::vector<std::complex<double>> work(lwork);
        //dsyev_(&jobvl, &uplo, &n, a.data(), &lda, w.data(),work.data(),&lwork,&info);
        zheev_(&jobz, & uplo, & n, a.data(),& lda, w.data(), work.data(), & lwork, rwork.data(), & info);
        if(info != 0){
            std::cout << "zheev fehlgeschlagen, info = " << info << "\n";
        }
    //Schreibe Groessen um
        int m=n_;
        ew = w;
        EV=matrix(m,m,a);
}
private:
    int n_;
    int m_;
    std::vector<T> vekm_;
};

matrix<double> iniT(double hquer, double omega,int n);

matrix<double> iniV(double hquer, double omega,int n);

matrix<double> inix(double hquer, double omega, double mass, int n);

matrix<double> iniDVRV(double omega, double mass,std::vector<double> gitterpunkte,int n);

matrix<double> iniTlegendre(double hquer,int n);

matrix<double> inixlegendre(int n);

std::vector<double> ortsgitter(double hquer,std::vector<double> ortsgrenzen,int gittergroesse );

matrix<std::complex<double>> fourierbasisT(double hquer,double masse,const std::vector<double>&ortsgitter,int gittergroesse);

/*template<typename T>
double Tgroßelem(std::vector<int>&i,std::vector<int>&j,std::vector<matrix<T>>& Tfs);*/

std::vector<double> absorptionskoeff_berechnen_aus_autokorrelation(const std::vector<double>& zeitgitter,const  std::vector<std::complex<double>>& autokorrelation,std::vector<double> frequenzgrenzen,double hquer);

#endif