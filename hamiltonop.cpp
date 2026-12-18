#include "hamiltonopclass.h"
#include <fstream>




Hamiltonoperator::Hamiltonoperator(std::vector<matrix<std::complex<double>>> TvectorausMatrizen,std::vector<double>Potential,std::vector<std::vector<double>> Faktorvektor)
    :T(TvectorausMatrizen),P(Potential),F(Faktorvektor)
{
f=static_cast<int>(T.size());
dimgroessen.resize(f);
for(int i=0;i<f;i++){
dimgroessen[i]=T[i].quadsize();
}
prod=vekeintragsprod(dimgroessen,f);
if(prod!=P.size()){
    throw "Potential hat die falsche Dimension.Hamiltonoperatorkonstruktion nicht moeglich.";
}

}



std::vector<std::complex<double>> Hamiltonoperator::operator *(const std::vector<std::complex<double>>& startvektor) const{
   /*
    //----------------------------------------------------------------------------------
    //1. Ansatz mit Modulorechnen( in indexuesetz)
    if(startvektor.size()!=prod){
        std::cout<< prod << "   " <<startvektor.size()<<std::endl;
        throw std::invalid_argument("Ergebnis ist fuer diese Vektorgroesse nicht definiert.");
    }else{
        double v=1.0;
        std::vector<std::complex<double>> ergebnisvektor(prod);
        std::vector<int> Basisfunktionmultiindex(f);
        for(int i=0;i<prod;i++){ //Schleife ueber alle Vektoreintraege
            std::complex<double> summe= 0.0;
            Basisfunktionmultiindex=indexuesetz(i,dimgroessen);
            
            for(int k=0;k<f;k++){ //Schleife ueber alle Freiheitsgrade
                std::complex<double> Matrixelementsumme=0.0;
                
                for(int j=0;j<dimgroessen[k];j++){ //Summe ueber alle Basisfunktionen in einem Freiheitsgrad
                    std::vector<int> vektoreintrag=Basisfunktionmultiindex;
                    vektoreintrag[k]=j;
                        if(F[k][0]!=0.0){
                        std::vector<int> dimgroessenneu(f-1);
                        std::vector<int>vektoreintragneu(f-1);
                        for(int x=0;x<f-1;x++){
                        if(x<k){
                            dimgroessenneu[x]=dimgroessen[x];    
                            vektoreintragneu[x]=vektoreintrag[x];
                        }else{
                            dimgroessenneu[x]=dimgroessen[x+1];
                            vektoreintragneu[x]=vektoreintrag[x+1];
                        }
                        }
    
                         v=F[k][indexruecksetz(vektoreintragneu,dimgroessenneu)];   
                        }
                    Matrixelementsumme=Matrixelementsumme+v*T[k](Basisfunktionmultiindex[k],j)*startvektor[indexruecksetz(vektoreintrag,dimgroessen)];
                    v=1.0;
                }
                summe=summe+Matrixelementsumme;
            }
     
        ergebnisvektor[i]=summe+P[i]*startvektor[i];
        }
    //return ergebnisvektor;
    }
    */
//---------------------------------------------------------------------------------------------

    
    if(startvektor.size()!=prod){
        std::cout<< prod << "   " <<startvektor.size()<<std::endl;
        throw std::invalid_argument("Ergebnis ist fuer diese Vektorgroesse nicht definiert.");
    }else{
        std::vector<std::complex<double>> ergebnisvektor(prod);
        for(int i=0;i<prod;i++){
            ergebnisvektor[i]={0.0,0.0};
        }
        std::vector<std::complex<double>> summationsvektoren(prod); 
        for(int k=0;k<f;k++){ //Schleife ueber alle Freiheitsgrade;
            int adimension=vekeintragsprod(dimgroessen,k);
            std::vector<int> dimensionen={adimension,dimgroessen[k]};
            int bdimension=vekeintragsprodauswahl(dimgroessen,k+1,f);  //Schleife ueber den ersten Index "a"
                for(int b=0;b<bdimension;b++){ //Schleife ueber den letzten Index "b";
                    for(int j=0;j<dimgroessen[k];j++){ //Schleife ueber den Tkin Zeilenindex "j"
                        for(int a=0;a<adimension;a++){ //Schleife ueber den ersten Index "a"
                        std::complex<double> Matrixelementsumme=0.0;
                        for(int c=0;c<dimgroessen[k];c++){  //Summe ueber Matrixelement mal Vektorelemen mit Index "c"
                            Matrixelementsumme= Matrixelementsumme+ T[k](j,c)*dreiindizetensorzugriff(a,c,b,dimensionen,startvektor);
                        }
                        dreiindizetensorzugriff(a,j,b,dimensionen,summationsvektoren)=Matrixelementsumme;
                    }
                }
            }
        if(F[k][0]!=0.0){
        summationsvektoren=vektoreintragproeintragprodukt(F[k],summationsvektoren);
        
        }
            ergebnisvektor=ergebnisvektor+summationsvektoren;
        }
        ergebnisvektor=ergebnisvektor+vektoreintragproeintragprodukt(P,startvektor);
        return ergebnisvektor;
    }
    
    }
 
std::vector<std::complex<double>> grundzustandspsilanczos(const Hamiltonoperator& H,const std::vector<std::complex<double>>& psi0,int krylovdim){
   std::vector<std::complex<double>> result= lanczos(H,psi0,krylovdim);
   std::cout<<"Der niedrigste Eigenwert ist"<<result[0]<<"H, "<<result[0]*219474.63<<"cm^-1\n";
   int psil=psi0.size();
   std::vector<std::complex<double>> wellenfunktion(psi0.size());
   for(int i;i<psil;i++){
    wellenfunktion[i]=result[i+krylovdim];
   }
   return wellenfunktion;
}

std::vector<double> eigenwertelanczos(const  Hamiltonoperator& H,const std::vector<std::complex<double>>& psi0,int krylovdim){
   std::vector<std::complex<double>> result= lanczos(H,psi0,krylovdim);
   std::vector<double> ew(krylovdim);
   for(int i=0;i<krylovdim;i++){
    ew[i]=result[i].real();
   }
   return ew;
}

std::vector<double> zeitgitter(double gesamtdeltat, int zeitpunktsanzahl){
    std::vector<double> zeitpunkte(zeitpunktsanzahl);
    zeitpunkte[0]=0.0;
    double zeitgitter_deltat=gesamtdeltat/(static_cast<double>(zeitpunktsanzahl-1));
    //std::cout<<zeitgitter_deltat<<"\n";

    for(int i=1;i<zeitpunktsanzahl;i++){
        zeitpunkte[i]=zeitpunkte[i-1]+zeitgitter_deltat;
    }
    return zeitpunkte;
}



std::vector<std::complex<double>> zeitpropagationsroutine (const Hamiltonoperator& H, const std::vector<std::complex<double>>& psi0,int krylovdim,double hquer,const std::vector<double>& zeitpunkte,double startdeltat){
int zeitpunktsanzahl=zeitpunkte.size();
double gesamtdeltat=zeitpunkte[zeitpunktsanzahl-1]-zeitpunkte[0];

std::vector<std::complex<double>> autokorrelation_vektor(zeitpunktsanzahl);
autokorrelation_vektor[0]=1.0;
std::vector<std::complex<double>> psit=psi0;
std::vector<std::complex<double>> psit_plusdeltat(psi0.size());
std::vector<std::complex<double>> psit_zurueckpropagiert(psi0.size());

if(startdeltat>zeitpunkte[1]-zeitpunkte[0]){
    throw std::invalid_argument("Startdelta muss kleiner als die Zeitgitterbreite sein");
}

//vekauslesen(zeitpunkte,zeitpunkte.size());
//double deltat=zeitgitter_deltat;
double deltat=startdeltat;
double deltat_zurueck;
double zeitabs=0.0;
double abweichung;
std::vector<std::complex<double>> diffvector(psi0.size());
std::cout<<"test1"<<std::endl;
//Beginne nun mit der Schrittweisen Berechnung der Wellenfunktion an jedem der errechneten Zeitpunkte
for(int k=0;k<zeitpunktsanzahl-1;k++){
    
    Zeitpropagationsschritt:    
    
    psit_plusdeltat= zeitpropagator (H, psit, krylovdim, hquer, deltat);
    deltat_zurueck=(-1.0)*deltat;
    psit_zurueckpropagiert=zeitpropagator(H, psit_plusdeltat, krylovdim, hquer, deltat_zurueck);
    for(int i=0;i<psi0.size();i++){
    diffvector[i]=psit[i]-psit_zurueckpropagiert[i];
    }
    //std::cout<<norm(psit)<<"\n";
    //std::cout<<norm(psit_plusdeltat)<<"\n";
    //std::cout<<norm(psit_zurueckpropagiert)<<"\n";
    std::cout<<norm(diffvector)<<"\n";
    abweichung=norm(diffvector);
    zeitabs=zeitabs+deltat;
    std::cout<<"Zeit:"<<(zeitabs/41.3410751207)<<" fs \n";

    if(abweichung>1.e-6){
        zeitabs=zeitabs-deltat;
        deltat=0.5*deltat;
        std::cout<<"Schritt abjelehnt! \n Fehler liegt bei: "<<abweichung<<"\n"<<std::endl; 
        goto Zeitpropagationsschritt;
    }else{
        if(zeitabs!=zeitpunkte[k+1]){
            deltat=1.9*deltat;
            
            if(deltat>(zeitpunkte[k+1]-zeitabs)){
                if((zeitpunkte[k+1]-zeitabs)<0.0){
                    throw std::invalid_argument("Bei der Schrittweite ist was falsch jelaufen");
                }
                
                deltat=zeitpunkte[k+1]-zeitabs;  
            //std::cout<<"angepasst bei:"<< k <<"\n"<<std::endl;
            }
            //deltat=deltat+500.0;
             psit=psit_plusdeltat;
            
            goto Zeitpropagationsschritt;
        
        }else{
            psit=psit_plusdeltat;
            autokorrelation_vektor[k+1]=skalarprodukt(psi0,psit_plusdeltat);
            std::cout<<k+2<<"te Autokorrelation wurde berechnet. Betrag:"<<std::abs(autokorrelation_vektor[k+1])<<std::endl;
        }
    }
    
}
std::cout<<"test3"<<std::endl;
/*
for(int k=0;k<zeitpunktsanzahl;k++){

    for(int i;i<zeitpunktsanzahl;i++){
    double normpsi0=norm(psi0);
std::complex<double> energieerwartungswert0= skalarprodukt(psi0,H*psi0);
psit_plusdeltat= zeitpropagator (H, psit, krylovdim, hquer, deltat);
double normpsit=norm(psit);
std::complex<double> energieerwartungswert= skalarprodukt(psit,H*psit);
std::cout<<"Pruefe Normerhalt:"<<normpsi0<<" vergleiche mit  "<< normpsit << "\n";
std::cout<<"Pruefe Energieerwartungswerte:"<<energieerwartungswert0 <<"  vergleiche mit:"<<energieerwartungswert<<"\n";
vektorautokorrelation[i]=skalarprodukt(psi0,psit);
}
}
*/
std::ofstream datei2("psi_von_Tende.dat");
datei2 << std::fixed << std::setprecision(10);
//std::fixed gibt doubles in dezimaldarstellung aus, setprrecision gibt an, wieviele nachkommastellen

for(int i=0;i<psit.size();i++){
    datei2 << psit[i] <<"\n";
}

datei2.close();
return autokorrelation_vektor;
}  



std::vector<std::complex<double>> zeitpropagator (const Hamiltonoperator& H, const std::vector<std::complex<double>>& psi0,int krylovdim,double hquer,double deltat){
//Benutze zunaechst das Lanczosverfahren, um durch Aufbau eines Krylovraums, Aufbau der tridiagonalen Hmatrix in dieser krylov?lanczsbasis und diagonalisierung die energieeigenwerte zu finden um damit
// den Zeitpropagator aufzubauen 
int n=krylovdim;
std::vector<std::complex<double>> beta(n+1);
int psilaenge=psi0.size();
int Iterationsschritt=0;
std::vector<std::complex<double>> alpha(n);
std::vector<std::vector<std::complex<double>>> lanczosvektoren(n+1);
double grundzustandsenergie=0.0;
double differenz;
lanczosvektoren[0]=psi0;

std::vector<std::complex<double>> zwischenvektor(n+1);
LanzcosIteration:
for(int i=0;i<n;i++){
if(i==0){
zwischenvektor=H*lanczosvektoren[i];
alpha[i]=skalarprodukt(lanczosvektoren[i],zwischenvektor);    
lanczosvektoren[i+1]=zwischenvektor+(((-1.0)*alpha[i])*lanczosvektoren[i]);
beta[i+1]=sqrt(skalarprodukt(lanczosvektoren[i+1],lanczosvektoren[i+1]));
lanczosvektoren[i+1]=normvek(lanczosvektoren[i+1]);   
}else{
zwischenvektor=H*lanczosvektoren[i];
alpha[i]=skalarprodukt(lanczosvektoren[i],zwischenvektor);    
lanczosvektoren[i+1]=zwischenvektor+(((-1.0)*alpha[i])*lanczosvektoren[i])+ (((-1.0)*beta[i])*lanczosvektoren[i-1]);
beta[i+1]=sqrt(skalarprodukt(lanczosvektoren[i+1],lanczosvektoren[i+1]));
lanczosvektoren[i+1]=normvek(lanczosvektoren[i+1]);
}
}

matrix<std::complex<double>> Htridiag(n,n);
for(int j=0;j<n;j++){
    for(int i=0;i<n;i++){
        Htridiag(i,j)= alpha[i]*d(i,j)+beta[j]*d(i+1,j);
    }
}

std::vector<double>eigenwerte(n);
matrix<std::complex<double>> eigenvektoren(n,n);
Htridiag.hermdiag(eigenwerte,eigenvektoren);

//Starte mit dem Aufbau des zeitpropagators
//Stelle zunaechst den Startvektor des Verfahrens (psi0) in der Krylovbasis dar, das ist einfach der erste Basisvektor also (1,0,0,.....0) 
std::vector<std::complex<double>>psi0Lanczosbasis(n);
for(int i=0;i<n;i++){
if(i==0){
    psi0Lanczosbasis[i]=1.0;
}else{
    psi0Lanczosbasis[i]=0.0;
}


}
matrix psi0_Lanczosbasis_matrixform(n,1,psi0Lanczosbasis);

//Berechne die Zeitpropagatormatrix
matrix<std::complex<double>> propagationsmatrix(n,n); 
for(int j=0;j<n;j++){
    for(int i=0;i<n;i++){
        propagationsmatrix(i,j)=d(i,j)*std::complex<double>{std::cos((-1.0/hquer)*eigenwerte[i]*deltat),std::sin((-1.0/hquer)*eigenwerte[i]*deltat)};
    }
}
matrix<std::complex<double>> psitlanczosbasismatrixform=eigenvektoren*propagationsmatrix*eigenvektoren.adjungiert()*psi0_Lanczosbasis_matrixform;
std::vector<std::complex<double>> psitlanczosbasis(n);
for(int i=0;i<n;i++){
   psitlanczosbasis[i]=psitlanczosbasismatrixform(i,0);
}

//Uebersetze diesen Vektor in DVR Basis 
std::vector<std::complex<double>> psit_DVR_basis(psilaenge);
for(int i=0;i<n;i++){
     psit_DVR_basis= psit_DVR_basis+psitlanczosbasis[i]*lanczosvektoren[i];
}

return psit_DVR_basis;

}


std::vector<std::complex<double>> lanczos(const Hamiltonoperator& H, const std::vector<std::complex<double>>& psi0,int krylovdim){
int n=krylovdim;
//std::vector<double> beta(n+1);
std::vector<std::complex<double>> beta(n+1);
int psilaenge=psi0.size();
int Iterationsschritt=0;
std::vector<std::complex<double>> alpha(n);
std::vector<std::vector<std::complex<double>>> lanczosvektoren(n+1);
double grundzustandsenergie=0.0;
double differenz;
lanczosvektoren[0]=psi0;
//lanczosvektoren[1]=psi0;

/*
for(int i=0;i<n;i++){
alpha[i]=skalarprodukt(lanczosvektoren[1],H*lanczosvektoren[1]);    
lanczosvektoren[2]=H*lanczosvektoren[1]+(((-1)*alpha[i])*lanczosvektoren[1])+ (((-1)*beta[i])*lanczosvektoren[0]);
beta[i+1]=sqrt(skalarprodukt(lanczosvektoren[2],lanczosvektoren[2]));
lanczosvektoren[0]=lanczosvektoren[1];
lanczosvektoren[1]=normvek(lanczosvektoren[2]);
}*/
std::vector<std::complex<double>> zwischenvektor(n+1);
LanzcosIteration:
for(int i=0;i<n;i++){
if(i==0){
zwischenvektor=H*lanczosvektoren[i];
alpha[i]=skalarprodukt(lanczosvektoren[i],zwischenvektor);    
lanczosvektoren[i+1]=zwischenvektor+(((-1.0)*alpha[i])*lanczosvektoren[i]);
beta[i+1]=sqrt(skalarprodukt(lanczosvektoren[i+1],lanczosvektoren[i+1]));
lanczosvektoren[i+1]=normvek(lanczosvektoren[i+1]);   
}else{
zwischenvektor=H*lanczosvektoren[i];
alpha[i]=skalarprodukt(lanczosvektoren[i],zwischenvektor);    
lanczosvektoren[i+1]=zwischenvektor+(((-1.0)*alpha[i])*lanczosvektoren[i])+ (((-1.0)*beta[i])*lanczosvektoren[i-1]);
beta[i+1]=sqrt(skalarprodukt(lanczosvektoren[i+1],lanczosvektoren[i+1]));
lanczosvektoren[i+1]=normvek(lanczosvektoren[i+1]);
}
}

matrix<std::complex<double>> Htridiag(n,n);
for(int j=0;j<n;j++){
    for(int i=0;i<n;i++){
        Htridiag(i,j)= alpha[i]*d(i,j)+beta[j]*d(i+1,j);
    }
}

std::vector<double>eigenwerte(n);
matrix<std::complex<double>> eigenvektoren(n,n);
Htridiag.hermdiag(eigenwerte,eigenvektoren);

//std::cout<<eigenwerte[0]<<"\n";

std::vector<std::complex<double>> grundzustandsvektorlanczosbasis(n);
for(int i=0;i<n;i++){
grundzustandsvektorlanczosbasis[i]=eigenvektoren(i,0);
}
//std::cout<<"test2"<<std::endl;

std::vector<std::complex<double>> grundzustandsvektorDVRBasis(psilaenge);
for(int i=0;i<psilaenge;i++){
//grundzustandsvektorDVRBasis[i]=0.0;
}
//std::cout<<"tes3"<<std::endl;
//Uebersetze diesen Vektor in DVR Basis und nutze diesen als Ausgangsbasis fuer neuen Lanczos
for(int i=0;i<n;i++){
    grundzustandsvektorDVRBasis=grundzustandsvektorDVRBasis+grundzustandsvektorlanczosbasis[i]*lanczosvektoren[i];
}
//std::cout<<"test4"<<std::endl;
differenz=sqrt((grundzustandsenergie-eigenwerte[0])*(grundzustandsenergie-eigenwerte[0]));
std::cout<<"Abstand zum letzten kleinsten Eigenwert:"<<differenz<<"\n"<<std::endl;


if(differenz>=1e-10){
std::cout<<"Grundzustandsenergie nach der  " << Iterationsschritt << "ten Iteration:" << eigenwerte[0] <<"\n"<<std::endl ;
Iterationsschritt=Iterationsschritt+1;    
grundzustandsenergie= eigenwerte[0];
lanczosvektoren[0]=normvek(grundzustandsvektorDVRBasis);
    goto LanzcosIteration;    
}else{
std::cout<<"Grundzustandsenergie nach der  " << Iterationsschritt << "ten Iteration:" << eigenwerte[0] <<"\n"<<std::endl ;
std::vector<std::complex<double>> resultvektor (psilaenge+n);
for(int i=0;i<n;i++){
resultvektor[i]=eigenwerte[i];
}
std::vector<std::complex<double>> normgrundzustandsvektorinDVRBasis=normvek(grundzustandsvektorDVRBasis);
for(int i=0;i<psilaenge;i++){
resultvektor[i+eigenwerte.size()]=normgrundzustandsvektorinDVRBasis[i];
}

return resultvektor;
}
}

