#include <iostream>
#include <cmath>
#include <vector>

class matrix{
public:    

    matrix(int Zeilenzahl, int Spaltenzahl, std::vector<double> eintragsvektor){
    n = Zeilenzahl ;
    m = Spaltenzahl ;
    vekm=eintragsvektor; 
    // int groesse= n*m ;  
    }

    double eraus(int i, int j){
        return vekm[(j-1)*n+i-1];
    }

    void erein(int i, int j, double eintrag){
        vekm[(j-1)*n+i-1]= eintrag ;  

    }

    void einlesen(){
        for(int i=0;i<n*m;i++){
        std::cin>>eintrag;
        vekm.push_back(eintrag);
        }
    }

    void auslesen(){
    for(int j=0;j<m;j++){
    std::cout << "Spalte " << j+1 << ":\n";
        for(int i=0;i<n;i++){    
        std::cout << vekm[j*n+i] << "\n";     
        }

    }
    }
    
    matrix operator + (matrix B){ //In Klammern steht hier das Element NACH dem Operatorsymbol, mit dem ersten wird die Klasse aufgrufne
      
        if((n != B.n)||(m != B.m)){
     // std::cout<< "Matrixsumme nicht definiert.\n" ; 
      }else{
       std::vector<double> resultvkm(n*m) ;
       for(int j=0;j<m;j++){
       for(int i=0;i<n;i++){
        resultvkm[j*n+i]=vekm[j*n+i]+B.vekm[j*n+i] ;
       }
       }
       matrix  C (n,m,resultvkm) ;
       return C ; 

      }
      }
      
      matrix operator * (matrix B){
       if(m==B.n){
        std::vector<double> prodvek(n*B.m);
        

         for(int j=0;j<B.m;j++){
       for(int i=0;i<n;i++){
        double spaltenzeilenprodukt = 0.0; 
        for(int k=0;k<m;k++){
        spaltenzeilenprodukt= eraus(i+1,k+1)*B.eraus(k+1,j+1)+ spaltenzeilenprodukt ;
        }
        prodvek[j*n+i]=spaltenzeilenprodukt ;
        }   
    }
       
       matrix  C (n,B.m,prodvek) ;
       return C ; 
       }else{
      // std::cout << "Matrixprodukt nicht definiert. \n" ;     
       } 
        }
    



private:
int n;
int m;
std::vector<double> vekm;
double eintrag;

};

int main(){
int An ;
int Am ;
int Bn ; 
int Bm ; 
std::vector<double> Avekm;
std::vector<double> Bvekm;

std::cout << "Gebe zuerst Zeilenzahl n und dann Spaltenzahl m der Matrix A an: \n" ;
    std::cin >> An ;
    std::cin >> Am ;

    matrix A(An,Am,Avekm);

    std::cout << "Gebe die Spaltenvektoren der Matrix A nacheinander ein:\n" ;
    A.einlesen();
// std::cout << "Die Elemente der Matrix A sind:\n";
// A.auslesen();

std::cout << "Gebe zuerst Zeilenzahl n und dann Spaltenzahl m der Matrix B an: \n" ;
    std::cin >> Bn ;
    std::cin >> Bm ;

    matrix B(Bn,Bm,Bvekm);

    std::cout << "Gebe die Spaltenvektoren der Matrix B nacheinander ein:\n" ;

    B.einlesen();
 
 std::cout << "Summe der Matrizen A und B: \n" ;
  matrix C = A + B ;
 if((An != Bn)||(Am != Bm)){
      std::cout<< "Matrixsumme nicht definiert.\n\n DU Hurensohn. \n" ;
      goto Matrixprodukt;
 } 
 C.auslesen(); 
 
 Matrixprodukt:
 std::cout << "Produkt der Matrizen A und B: \n" ;
 matrix D = A * B;
if(Am != Bn){
      std::cout<< "Matrixprodukt nicht definiert.\n" ;
      goto Ende ; 
 } 
 D.auslesen() ;
 Ende:
 std::cout << " ----------------------------" ; 
// std::cout << "Die Elemente der Matrix A sind:\n";
// A.auslesen();
 

}