#ifndef functions
#define functions

#include <iostream>
#include <cmath>
#include <vector>
#include <complex>
#include <random>


//Allgemeine Funktionen

    //Dirac'sche Deltafunktion
        double d(int i, int j);

    //Systempotential V
        double potential(double omega, double mass, double x);

    //Indexfunktionen
        std::vector<int> indexuesetz(int i,std::vector<int> basisgroessen);

        int indexruecksetz(std::vector<int> Multiindextupel,std::vector<int> basisgroessen);
//---------------------------------------------------

//Freie Vektorfunktionen
    //allgemeine Vektorroutinen
        template <typename T>
        void vekauslesen(const std::vector<T> v,int n){
        //n ist anzahl der stellen die er ausschreibt
            if constexpr(std::is_same_v<T,std::complex<double>>){
                for(int i=0;i<n;i++){
                    std::cout << v[i].real() <<"+  i"<< v[i].imag()<< "\n";
                }
                std::cout << "\n \n";
            }else{
                for(int i=0;i<n;i++){
                    std::cout << v[i] << "\n";
                }
                std::cout << "\n \n";
            }
        }

        template <typename T>
        void vekeinlesen(std::vector<T> v){
            int n=v.size();
            if constexpr(std::is_same_v<T,std::complex<double>>){
                for(int i=0;i<n;i++){
                    std::cin>>Real(v[i]);
                    std::cin>>Imag(v[i]);
                }
            }else{
                for(int i=0;i<n;i++){
                    std::cin >> v[i];
                }    
            } 
             std::cout << "\n \n" <<std::endl;
        }       



    //Vektor"fakultaets"-Funktion    
    int vekeintragsprod(const std::vector<int>& vektor,int n);

    int vekeintragsprodauswahl(const std::vector<int>& vektor, int m, int n);    
    

    //Vektorraumverknuepfungen
   
        //Skalar mal Vektor
      
            //Operator
            template<typename T>
            std::vector<T> operator * ( const T b,const std::vector<T> & a){
                int n=a.size();
                std::vector<T> c(n);
                for(int i=0;i<n;i++){
                    c[i]=b*a[i];
                }
                return c;
            }
        
            //Funktion
            std::vector<double> skalarvektor(double skalar, std::vector<double> vektor);


        //Vektor plus Vektor
        
        //Operator
        template<typename T>
        std::vector<T> operator + (const std::vector<T>& a,const std::vector<T>& b){
        int n=a.size();
        if(n!=b.size()){
            throw std::invalid_argument("Vektorsumme nicht definiert fuer Vektoren mit ungleich vielen Komponenten.");
        }
        std::vector<T> c(n);
        for(int i=0;i<n;i++){
            c[i]=a[i]+b[i];
        }
        return c;
        }

        //Funktion
        std::vector<double> summe(const std::vector<double>& a,const std::vector<double>& b);

        //Zwei Vektoren Eintrag pro Eintrag miteinander multiplizieren
        template <typename T, typename U>
        std::vector<U> vektoreintragproeintragprodukt(const std::vector<T>& Avector , const std::vector<U>& Bvector){
            int a=Avector.size();
            if(a!=Bvector.size()){
                throw std::invalid_argument("Vektoren haben ungleich viele Eintraege");
            }else{
            std::vector<U> result(a);
            for(int i=0;i<a;i++){
                result[i]=Avector[i]*Bvector[i];
            }
            return result;
            }
        }
    
    
    //Funktionen in den Grundkoerper
    
    //Skalarprodukt
    template<typename T>
    T skalarprodukt(const std::vector<T>& Bra, const std::vector<T>& Ket){
    int n=Bra.size();
    if(n!=Ket.size()){
        throw std::invalid_argument("euklidisches Skalarprodukt nicht definiert fuer Vektoren mit ungleich vielen Komponenten.");    
    }
    if constexpr(std::is_same_v<T,std::complex<double>>){
        T c;
        for(int i=0;i<n;i++){
            if(i==0){
                c=std::conj(Bra[i])*Ket[i];
            }else{
            c=c+std::conj(Bra[i])*Ket[i];
            }
        }
    return c;
    }else{
    T c=0;
        for(int i=0;i<n;i++){
           c=c+Bra[i]*Ket[i];
        }    
    return c;
    }
     
    }    

    
    
    
    //Norm
    template <typename T>
    double norm(const std::vector<T>& vector){
    int n=vector.size();
    double normm;
    T sprod=skalarprodukt(vector,vector);
    if constexpr(std::is_same_v<T,std::complex<double>>){
    normm=sqrt(sprod.real());
    }else{ 
    normm=sqrt(sprod);
    }
    return normm;
    }
   
   
    
    //Abbildungen in den Vektorraum

    //Abbildung bildet Vektor auf lamda* Vektor ab, sodass lamdba*Vektor normiert ist
    template <typename T>
    std::vector<T> normvek(const std::vector<T>& zunormen){
    int n=zunormen.size();
    double normquadrat=skalarprodukt(zunormen,zunormen).real();
    double norm=sqrt(normquadrat);
    double vorfaktor=1.0/norm;
    std::vector<T> ergebnisvektor(n);
    for(int i=0;i<n;i++){
        ergebnisvektor[i]=vorfaktor*zunormen[i];
    }
    return ergebnisvektor;
    }

    //Zufälligen komplexen Vektor einer bestimmten Groeße erstellen
    std::vector<std::complex<double>> normtestvektor(int nhochf);
   

    template <typename T>
    T& dreiindizetensorzugriff(const int& i,const int& j,const  int& l,const  std::vector<int>& dims, std::vector<T>& vector){
        return vector[i+dims[0]*j+dims[0]*dims[1]*l];
    }

    template <typename T>
    const T& dreiindizetensorzugriff(const int& i,const int& j,const  int& l,const  std::vector<int>& dims,const  std::vector<T>& vector){
        return vector[i+dims[0]*j+dims[0]*dims[1]*l];
    }

    
#endif