#include "matrixclass.h"

class Hamiltonoperator{
public:
    Hamiltonoperator(std::vector<matrix<std::complex<double>>> TvectorausMatrizen,std::vector<double>Potential,std::vector<std::vector<double>> Faktorvektor);
    
    std::vector<std::complex<double>> operator *(const std::vector<std::complex<double>>& vektor) const;  


private:
std::vector<matrix<std::complex<double>>> T;
std::vector<double> P;
std::vector<std::vector<double>> F;
std::vector<int> dimgroessen;
int f{};
int prod{};
};

std::vector<double> eigenwertelanczos(const Hamiltonoperator& H,const std::vector<std::complex<double>>& psi0,int krylovdim);

std::vector<std::complex<double>> grundzustandspsilanczos(const Hamiltonoperator& H,const std::vector<std::complex<double>>& psi0,int krylovdim);

std::vector<double> zeitgitter(double gesamtdeltat, int zeitpunktsanzahl);

std::vector<std::complex<double>> zeitpropagationsroutine (const Hamiltonoperator& H, const std::vector<std::complex<double>>& psi0,int krylovdim,double hquer,const std::vector<double>& zeitpunkte,double startdeltat);

std::vector<std::complex<double>> zeitpropagator (const Hamiltonoperator& H, const std::vector<std::complex<double>>& psi0,int krylovdim,double hquer,double deltat);

std::vector<std::complex<double>> lanczos(const Hamiltonoperator& H, const std::vector<std::complex<double>>& psi0,int krylovdim);