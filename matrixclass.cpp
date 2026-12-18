#include "matrixclass.h"
#include <iomanip>
#include <fstream>
                     
//--------------------------------------------------------
//Matrixdefinitionen
//T Matrix in Hermite-DVR Basis    
matrix<double> iniT(double hquer, double omega,int n){
    std::vector<double> Tvek (n*n) ;
    matrix<double> T(n,n,Tvek);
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

//Ortsmatrix in Hermitefunktionen
matrix<double> inix(double hquer, double omega, double mass, int n){
    std::vector<double> xvek (n*n);
    matrix x(n,n,xvek);
    double vfx= sqrt(hquer/(2*omega*mass)) ;
        for(int j=0;j<n;j++){
        for(int i=0;i<n;i++){
            double k= vfx*(sqrt(i)*d(i,j+1)+sqrt(i+1)*d(i,j-1));
            x.erein(i,j,k);
            }
        }
    return x;

}

//V Matrix fuer 1 dim HO in Hermitefunktionen
matrix <double>iniV(double hquer, double omega,int n){
    std::vector<double> Vvek (n*n);
    matrix V(n,n,Vvek);
    double vfV= hquer*omega/4 ;
        
    for(int j=0;j<n;j++){
        for(int i=0;i<n;i++){
            //if(i==0){
              //  double k= vfV*(sqrt(i+1)*0*d(i,j+2)+(2*i+1)*d(i,j)+sqrt(i+1)*sqrt(i+2)*d(i,j-2));
               // V.erein(i,j,k);
            //}else{
                double k= vfV*(sqrt(i+1)*sqrt(i-1+1)*d(i,j+2)+(2*i+1)*d(i,j)+sqrt(i+1+1)*sqrt(i+2+1)*d(i,j-2));
                V.erein(i,j,k);
            
        }
    }
    return V;
}

matrix<double> iniDVRV(double omega, double mass,std::vector<double> gitterpunkte,int n){
    std::vector<double> vvek (n*n);
    matrix v(n,n,vvek);
    for(int j=0;j<n;j++){
        for(int i=0;i<n;i++){
            v(i,j)= potential(omega, mass, gitterpunkte[i])*d(i,j);
            }
        }
    return v;



}

//Legendre DVR
matrix<double> iniTlegendre(double hquer,int n){
    matrix<double> T(n,n);
    double vfT= (hquer*hquer);
        
    for(int j=0;j<n;j++){
        for(int i=0;i<n;i++){
            
                double k=vfT*j*(j+1)*d(i,j);
                T.erein(i,j,k);          
        }
    }
    return T;
}

matrix<double> inixlegendre(int n){
    matrix<double> x(n,n);
        for(int j=0;j<n;j++){
        for(int i=0;i<n;i++){
            double k= sqrt((2.0*i+1.0)/2.0)*sqrt((2.0*j+1.0)/2.0)*(1.0/(2.0*j+1.0))*((j+1)*(2.0/(2.0*i+1.0))*d(i,j+1)+j*(2.0/(2.0*i+1.0))*d(i,j-1));
        
            x.erein(i,j,k);
            }
        }
    return x;

}

//Fouriergitter

std::vector<double> ortsgitter(double hquer,std::vector<double> ortsgrenzen,int gittergroesse ){

    std::vector<double> ortsgitter(gittergroesse);
    std::vector<double> impulsgitter(gittergroesse);
    std::vector<double> impulsgrenzen(2);

    //Berechne zunaechst die Ortsgitterpunkte
    double deltax=((ortsgrenzen[1]-ortsgrenzen[0])/(gittergroesse));
    for(int i=0;i<gittergroesse;i++){
        ortsgitter[i]=ortsgrenzen[0]+(deltax/2.0)+deltax*(i);
    }
    return ortsgitter;
}




matrix<std::complex<double>> fourierbasisT(double hquer,double masse,const std::vector<double>& ortsgitter,int gittergroesse){

    double deltax=ortsgitter[1]-ortsgitter[0];    
    //Berechne nun die Impulsgitterpunkte, einer ist dabei der Nullimpuls
    std::vector<double> impulsgitter(gittergroesse);
    std::vector<double> impulsgrenzen(2);
    double deltap=(std::acos(-1)*hquer)/(deltax*gittergroesse);
    //double deltap=(6.62607015*(1e-34))/deltax;
    //double deltap=(4.135667696*(1e-15))/deltax;
    int mstrich=static_cast<int>((gittergroesse-1)/2);

     impulsgrenzen[0]=-gittergroesse*deltap;
     for(int i=0;i<gittergroesse;i++){
       impulsgitter[i]=impulsgrenzen[0]+2*deltap*i;
    }
    //vekauslesen(ortsgitter,ortsgitter.size());
    //vekauslesen(impulsgitter,impulsgitter.size());
    //Berechne Tstrich direkt als matrixmultiplikation von U+ und T*U, T ist dabei eine diagonalmatrix und wird einfach auf auf die diagonale zu U geschrieben
    //U ist hier die Matrix die von links an die T basis geschoben wird
    matrix<std::complex<double>> U(gittergroesse,gittergroesse);
        std::complex<double> eintrag;    
    for(int j=0;j<gittergroesse;j++){
            for(int i=0;i<gittergroesse;i++){
                eintrag={std::cos((-1/hquer)*(impulsgitter[j]*ortsgitter[i])),std::sin((-1/hquer)*impulsgitter[j]*ortsgitter[i])};
                U(i,j)=eintrag/sqrt(gittergroesse);
            }
        }


    matrix<std::complex<double>> Ukreux = U.adjungiert();    
    //Der kinetische Energieoperator T in den ebenen Wellen ist diagonal, die Multiplikation mit der diagonal Matrix wird hier durch aufaddition der diagonaleinträge umgesetzt
    for(int i=0;i<gittergroesse;i++){
        for(int j=0;j<gittergroesse;j++){
        Ukreux(i,j)=Ukreux(i,j)*(1/(2*masse))*hquer*hquer*impulsgitter[i]*impulsgitter[i];
    }
    }
    matrix<std::complex<double>> Tstrich= U*Ukreux;

    return Tstrich;
}


std::vector<double> absorptionskoeff_berechnen_aus_autokorrelation(const std::vector<double>& zeitgitter,const  std::vector<std::complex<double>>& autokorrelation, std::vector<double> frequenzgrenzen,double hquer){

        double deltat=zeitgitter[1]-zeitgitter[0];
        int gittergroesse=zeitgitter.size();    
    //Berechne nun die Energiegitterpunkte, da hquer als 1 gewaehlt ist, kann man genauso gut die frequenzenbetrachten. konstanten/vorfaktoren werden weggelassen im gegensatz zum FTCA skript
    std::vector<double> frequenzgitter(gittergroesse);
    
    

 

    //Berechne zunaechst die Frequenzgitterpunkte
    double deltaf=((frequenzgrenzen[1]-frequenzgrenzen[0])/(gittergroesse-1.0));
        frequenzgitter[0]=0.0;
    for(int i=1;i<gittergroesse;i++){
        frequenzgitter[i]=frequenzgrenzen[0]+deltaf*(i);
    }
    
   /*double deltaf=(2*std::acos(-1)*hquer)/(deltat*gittergroesse);
    for(int i=0;i<gittergroesse;i++){
        frequenzgitter[i]=frequenzuntergrenze+deltaf*i;
    }
    */
    matrix<std::complex<double>> U(gittergroesse,gittergroesse);
        std::complex<double> eintrag;    
    for(int j=0;j<gittergroesse;j++){
            for(int i=0;i<gittergroesse;i++){
                eintrag={std::cos((1.0/hquer)*(frequenzgitter[i]*zeitgitter[j])),std::sin((1.0/hquer)*frequenzgitter[i]*zeitgitter[j])};
                U(i,j)=eintrag/sqrt(gittergroesse);
            }
        }

    std::vector<std::complex<double>> fouriertransformierte_autokorrelation= U*autokorrelation;

    //Berechne nun aus der fouriertransformierten Autokorrelation den Realteil und multipliziere mit omega

    std::vector<double> sigma(gittergroesse);

    for(int i=0;i<gittergroesse;i++){
        if(i==0){
             sigma[i]=frequenzgitter[i]*0.5*(fouriertransformierte_autokorrelation[i]).real();
        }else{
        sigma[i]=frequenzgitter[i]*(fouriertransformierte_autokorrelation[i]).real();
    }
}
    std::ofstream datei3("spektrum2.dat");
datei3 << std::fixed << std::setprecision(10);
//std::fixed gibt doubles in dezimaldarstellung aus, setprrecision gibt an, wieviele nachkommastellen

for(int i=0;i<gittergroesse;i++){
    datei3 << (frequenzgitter[i]*27.2114) << "  "<<sigma[i] <<"\n";
}

datei3.close();
    return sigma ;




    }
