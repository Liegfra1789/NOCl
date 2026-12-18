#include "functions.h"

int main(){

std::vector<int>basisgroessen={21,63,57,38,92};
int i;
std::cout<< "Gebe Index ein: \n";
std::cout<< "Maximale Indexgroesse:"<< vekeintragsprod(basisgroessen,5) << "\n";
std::cin >> i;
std::cout<< "\n";
if(i>vekeintragsprod(basisgroessen,5)){
    std::cout<< "Unpassender Index \n";
}else{
std::vector<int> Multitupel=indexuesetz(i,basisgroessen);
vekintauslesen(Multitupel,5);
int ergebnis=indexruecksetz(Multitupel,basisgroessen);    
std::cout<< ergebnis <<"\n";
}


}