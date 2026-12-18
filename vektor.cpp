#include <iostream>
#include <cmath>
#include <vector>

std::vector <double> v1;
std::vector <double> v2;

std::vector <double> operator + (std::vector<double> v1,std::vector<double> v2) {
 if(size(v1)!=size(v2)){
 std::cout << "Vektordimensionen ungleich" ;
 }else{ 
 std::vector<double> ergebnis(v1.size());
 std::cout << "size of ergebnis: " << ergebnis.size() << "\n";
 for(int i=0; i<v1.size(); i++){
    ergebnis[i]=v2[i]+v1[i];
}
return ergebnis ;
}
}

double operator * (std::vector<double>v1,std::vector<double>v2){
 if(size(v1)!=size(v2)){
 std::cout << "Vektordimensionen ungleich" ;
 }else{ 
  double ergebnis=0.0 ;
  for(int i=0;i<size(v1);i++){
  ergebnis=v1[i]*v2[i]+ergebnis ;  
  }
 return ergebnis;

}
}

int main(){
double value;
std::vector <double> a;
std::vector <double> b;
//if(A.empty()){
//    std::cout << "vector is empty\n";
//}

std::cout << "Gebe Dimension und Eintraege des Vektors a ein \n";    
int dim_vector;
std::cin >> dim_vector;
for(int i=0; i<dim_vector;i++){
 std::cin>> value;
 a.push_back(value);
}

std::cout << "Gebe Dimension und Eintraege des Vektors b ein \n";    
std::cin >> dim_vector;
for(int i=0; i<dim_vector;i++){
 std::cin>> value;
 b.push_back(value);
}

//for(int i=0; i<dim_vector; i++){
// std::cout << "Vektoreintrag " << i+1 << " : " << A[i]<< "\n" ;
//}

std::cout << "Sollen beide Vektoren addiert (0) oder ihr Skalarprodukt berechnet (1) werden? \n";
int wahlzahl ;
std::cin >> wahlzahl ;

std::cout << "wahlzahl: " << wahlzahl << "\n";
if(wahlzahl==0){
std::vector<double> summe = a + b ;     
std::cout<< "Ergebnisvektor c lautet \n"; 
for(int i=0; i< summe.size(); i++){
std::cout<< summe[i]<< "\n" ;
}
}else if(wahlzahl==1){
double skalarprodukt= a*b ;
std::cout << skalarprodukt << "\n";
}else{
std::cout<<"Falsche Eingabe \n"<<"\n"<<"\n"<<"Du Hurensohn\n";
}


//if(true){
//    std::cout << "true\n";
//}

//if(false){
//    std::cout << "false\n";
//}

//if(0){
 //   std::cout << "falsy\n";/
//}

//if(1){
  //  std::cout << "truthy\n";
//}

//if(788735){
  //  std::cout << "truthy\n";
//}

//bool t = true;
//bool f = false;
//std::cout << "t is true: " << t << "\n";
//std::cout << "f is false: " << f << "\n";

}

