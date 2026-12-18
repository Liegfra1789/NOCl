#include <iostream>
#include <cmath>


class complex {
public:
  complex(double Realteil, double Imteil){
    Re=Realteil;
    Im=Imteil;
  }

  double absolute_value() const{
    return std::sqrt(Re*Re+ Im*Im);
  }

  void print() const{
    std::cout << Re << "+" << Im << "i\n";
  }

  complex operator * (complex to_multiply) const{
    complex result((Re * to_multiply.Re)-Im*to_multiply.Im,Re*to_multiply.Im+Im*to_multiply.Re);
    return result;
  }

  double get_Re() const{
    return Re;
  }

private:
  double Re ;
  double Im ;


};


int main()
{
  std::cout <<"Gebe Realteil und Imaginaerteil einer komplexen Zahl A ein\n";

  double Re;
  double Im;
  std::cin >> Re;
  std::cin >> Im;
  const complex z1(Re,Im);

  std::cout <<"Gebe Realteil und Imaginaerteil einer komplexen Zahl B ein\n";
  std::cin >> Re;
  std::cin >> Im;
  const complex z2(Re,Im);

  std::cout << "Betrag von A: " << z1.absolute_value() << "\n";
  std::cout << "Betrag von B: " << z2.absolute_value() << "\n";
  std::cout << "A mal B: ";
  const complex Produkt =  z2 * z1;
  Produkt.print();
  if(Produkt.get_Re() >= 0.){
    std::cout << "Realteil positiv\n";
  }else{
    std::cout << "Realteil negativ\n";
  }
}