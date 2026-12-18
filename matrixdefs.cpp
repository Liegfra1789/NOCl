#include<iostream>
#include<cmath>
#include<vector>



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