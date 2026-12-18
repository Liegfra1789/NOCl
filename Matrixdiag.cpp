#include <iostream>
#include <cmath>
#include <vector>




extern "C" void dgeev_(char* jobvl, char* jobvr, int* n, double* a, int* lda,
                       double* wr, double* wi, double* vl, int* ldvl,
                       double* vr, int* ldvr, double* work, int* lwork, int* info);

extern "C" void dsyev_(char* jobvl, char* uplo, int* n, double* a, int* lda,
                       double* w, double* work, int* lwork, int* info);                       
class matrix{
public:    

    matrix(int Zeilenzahl, int Spaltenzahl, std::vector<double> eintragsvektor)
        : n_(Zeilenzahl), m_(Spaltenzahl), vekm_(eintragsvektor)
    {
    // int groesse= n*m ;  
    }

    double& operator() (int i, int j){
        return vekm_[j*n_+i];
    }

    const double& operator() (int i, int j) const{
        return vekm_[j*n_+i];
    }

    double eraus(int i, int j) const{
        return vekm_[j*n_+i];
    }

    void erein(int i, int j, double eintrag){
        vekm_[j*n_+i]= eintrag ;  

    }

    void einlesen(){
        for(int i=0;i<n_*m_;i++){
        std::cin>>eintrag_;
        vekm_.push_back(eintrag_);
        }
    }

    void auslesen() const{
    for(int j=0;j<m_;j++){
    std::cout << "Spalte " << j+1 << ":\n";
        for(int i=0;i<n_;i++){    
        std::cout << vekm_[j*n_+i] << "\n";     
        }

    }
    std::cout << "\n \n";
    }

    //In Klammern steht hier das Element NACH dem Operatorsymbol, mit dem ersten wird die Klasse aufgrufne
    matrix operator + (matrix B){ 
      if((n_ != B.n_)||(m_ != B.m_)){
        // std::cout<< "Matrixsumme nicht definiert.\n" ; 
      }else{
       std::vector<double> resultvkm(n_*m_) ;
       for(int j=0;j<m_;j++){
            for(int i=0;i<n_;i++){
                resultvkm[j*n_+i]=vekm_[j*n_+i]+B.vekm_[j*n_+i] ;
            }
       }
       
       matrix  C (n_,m_,resultvkm) ;
       return C ; 
      }
    }
      
      matrix operator * (matrix B){
       if(m_==B.n_){
        std::vector<double> prodvek(n_*B.m_);
        

       for(int j=0;j<B.m_;j++){
            for(int i=0;i<n_;i++){
                double spaltenzeilenprodukt = 0.0; 
                for(int k=0;k<m_;k++){
        spaltenzeilenprodukt= eraus(i,k)*B.eraus(k,j)+ spaltenzeilenprodukt ;
        }
        prodvek[j*n_+i]=spaltenzeilenprodukt ;
        }   
    }
       
       matrix  C (n_,B.m_,prodvek) ;
       return C ; 
       }else{
        throw std::invalid_argument("dimensions do not match");
      // std::cout << "Matrixprodukt nicht definiert. \n" ;     
       } 
        }
    
    
    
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

        
        void sydiag(std::vector<double>& ew, matrix& EV){
                    /*std::vector<double> odreieckmat(n_*n_);
                    int m=n_;
                    matrix A(m,m,odreieckmat);
                    for(int j=0; j<n_;j++){
                        for(int i=0; i<j+1;i++){
                        A.erein(i,j,vekm_[j*n_+i]);
                        }
                    }
                    std::cout<<"test \n";
                    */
                    std::vector<double> a= vekm_;
                    int m=n_;
                    matrix A(m,m,a);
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
                    ew = w;
                    EV=A;
                    }
                        


    void cvekauslesen() const{
                for(int i=0;i<n_/2;i++){
  std::cout << "Re: " << vekm_[i] <<" + Im: " << vekm_[n_/2+i] << "\n" ;
                }

}
                   
private:
int n_;
int m_;
std::vector<double> vekm_;
double eintrag_;
};



//Funkionen
//-----------------------------------------------------------------------
    void vekauslesen(std::vector<double> v,int n){
        //n ist Groesse des Vektors
        for(int i=0;i<n;i++){
        std::cout << v[i] << "\n";
        }
        std::cout << "\n \n";
    }

    double d(int i, int j){ 
    double c ;
    if(i==j){
        return c=1 ;
    }else{
        return c=0.0 ; 
    }
    }
    

    matrix iniT(double hquer, double omega,int n){
        std::vector<double> Tvek (n*n) ;
        matrix T(n,n,Tvek);
        double vfT= - (hquer*omega)/4 ;
        
        for(int j=0;j<n;j++){
            for(int i=0;i<n;i++){
                if(i==0){
                    double k= vfT*(sqrt(i)*0*d(i,j+2)-(2*i+1)*d(i,j)+sqrt(i+1)*sqrt(i+2)*d(i,j-2));
                    T.erein(i,j,k);
                }else{
                    double k= vfT*(sqrt(i)*sqrt(i-1)*d(i,j+2)-(2*i+1)*d(i,j)+sqrt(i+1)*sqrt(i+2)*d(i,j-2));
                    T.erein(i,j,k);
                }
            }
        }
        return T;
    }

    matrix iniV(double hquer, double omega,int n){
        std::vector<double> Vvek (n*n);
        matrix V(n,n,Vvek);
        double vfV= hquer*omega/4 ;
        
        for(int j=0;j<n;j++){
            for(int i=0;i<n;i++){
                if(i==0){
                    double k= vfV*(sqrt(i)*0*d(i,j+2)+(2*i+1)*d(i,j)+sqrt(i+1)*sqrt(i+2)*d(i,j-2));
                    V.erein(i,j,k);
                }else{
                     double k= vfV*(sqrt(i)*sqrt(i-1)*d(i,j+2)+(2*i+1)*d(i,j)+sqrt(i+1)*sqrt(i+2)*d(i,j-2));
                    V.erein(i,j,k);
                }
            }
        }
        return V;
    }


    
//-------------------------------------------------------------------------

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














