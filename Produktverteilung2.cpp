#include <iostream>
#include <cmath>
#include <vector>
#include <fstream>
#include <iomanip>
#include <complex>
#include <string>
#include <stdexcept>
#include <cstddef>

#include "matrixclass.h"
#include "functions.h"
#include "hamiltonopclass.h"

using Complex = std::complex<double>;

std::vector<Complex> liesWellenfunktion(
    const std::string& dateiname,
    std::size_t anzahl)
{
    std::ifstream datei(dateiname);
    if (!datei) {
        throw std::runtime_error("Kann " + dateiname + " nicht oeffnen.");
    }

    std::vector<Complex> psi(anzahl);
    for (std::size_t i = 0; i < psi.size(); ++i) {
        if (!(datei >> psi[i])) {
            throw std::runtime_error(
                "Lesefehler in " + dateiname
                + " bei Koeffizient " + std::to_string(i));
        }
    }
    return psi;
}

// Berechnet die Verteilungen eines Freiheitsgrades in beiden Basen.
// Speicherlayout: iNO + nNO * (iDiss + nDiss * iWinkel).
void produktverteilungen(
    const std::vector<Complex>& psi,
    std::size_t achsengroesse,
    std::size_t stride,
    matrix<Complex>& basiswechsel,
    std::vector<double>& ort_bq,
    std::vector<double>& transformiert_bq)
{
    const std::size_t blockgroesse = achsengroesse * stride;
    if (blockgroesse == 0 || psi.size() % blockgroesse != 0) {
        throw std::runtime_error("Vektorgroesse passt nicht zum Gitter.");
    }

    ort_bq.assign(achsengroesse, 0.0);
    transformiert_bq.assign(achsengroesse, 0.0);
    std::vector<Complex> schnitt(achsengroesse);

    for (std::size_t block = 0; block < psi.size(); block += blockgroesse) {
        for (std::size_t offset = 0; offset < stride; ++offset) {
            // Die beiden anderen Koordinaten sind innerhalb des Schnitts fest.
            for (std::size_t i = 0; i < achsengroesse; ++i) {
                schnitt[i] = psi[block + offset + i * stride];
                ort_bq[i] += std::norm(schnitt[i]);
            }

            const std::vector<Complex> transformiert = basiswechsel * schnitt;

            for (std::size_t i = 0; i < achsengroesse; ++i) {
                transformiert_bq[i] += std::norm(transformiert[i]);
            }
        }
    }
}

void schreibeVerteilung(
    const std::string& dateiname,
    const std::vector<double>& t0_bq,
    const std::vector<double>& tende_bq)
{
    if (t0_bq.size() != tende_bq.size()) {
        throw std::runtime_error(
            "Unterschiedliche Vektorgroessen fuer " + dateiname);
    }

    std::ofstream datei(dateiname);
    if (!datei) {
        throw std::runtime_error("Kann " + dateiname + " nicht oeffnen.");
    }

    datei << "# i P_t0 P_tEnde\n";
    datei << std::scientific << std::setprecision(15);

    for (std::size_t i = 0; i < t0_bq.size(); ++i) {
        datei << i << ' ' << t0_bq[i] << ' ' << tende_bq[i] << '\n';
    }

    datei.close();
    if (!datei) {
        throw std::runtime_error("Schreibfehler in " + dateiname);
    }
}

int main()
{
    try {
        double hquer = 1.0;
        int NOAbstandgittergroesse = 24;
        int DissKordgittergroesse = 96;
        int Winkelkoordgroesse = 60;

        const std::size_t strideNO = 1;
        const std::size_t strideDiss = NOAbstandgittergroesse;
        const std::size_t strideWinkel = strideDiss * DissKordgittergroesse;
        const std::size_t anzahl = strideWinkel * Winkelkoordgroesse;

        // Grundzustand und zuletzt propagierte Wellenfunktion einlesen.
        const std::vector<Complex> psi0 =
            liesWellenfunktion("grundzustandswellenfunktion.dat", anzahl);
        const std::vector<Complex> psit =
            liesWellenfunktion("psi_von_Tende.dat", anzahl);

        // Reduzierte Massen und Kraftkonstanten wie in der Vorlage.
        double masseN = 14.003074 * 1822.888486;
        double masseO = 15.994915 * 1822.888;
        double masseCl = 34.968853 * 1822.888;

        double muev = 1 / ((1.0 / masseN) + (1.0 / masseO));
        double muediss = 1 / ((1.0 / (masseN + masseO)) + (1.0 / masseCl));

        std::vector<double> k = {0.8987, 0.0874, 0.1137, 0.0122};
        std::vector<double> requ = {2.155, 3.729, 4.989};
        double omega1 = sqrt(k[0] / muev);

        // -------------------------------------------------------------
        // NO-Abstandskoordinate: Ortsbasis und HO-Eigenfunktionsbasis
        // -------------------------------------------------------------
        matrix<double> Tv = iniT(hquer, omega1, NOAbstandgittergroesse);
        matrix<double> NOortsmatrix =
            inix(hquer, omega1, muev, NOAbstandgittergroesse);

        std::vector<double> NOgitterpunkte(NOAbstandgittergroesse);
        matrix<double> NODVRBasis(
            NOAbstandgittergroesse, NOAbstandgittergroesse);
        NOortsmatrix.sydiag(NOgitterpunkte, NODVRBasis);

        matrix<std::complex<double>> NODVRBasis_complex =
            NODVRBasis.als_complex();
        matrix<Complex> NOTransformation = NODVRBasis_complex.adjungiert();

        std::vector<double> novector_t0_bq, novector_tende_bq;
        std::vector<double> novector_t0_HOeigen_bq, novector_tende_HOeigen_bq;

        produktverteilungen(
            psi0, NOAbstandgittergroesse, strideNO, NOTransformation,
            novector_t0_bq, novector_t0_HOeigen_bq);
        produktverteilungen(
            psit, NOAbstandgittergroesse, strideNO, NOTransformation,
            novector_tende_bq, novector_tende_HOeigen_bq);

        // -------------------------------------------------------------
        // Dissoziationskoordinate: Ortsbasis und Impulsbasis
        // -------------------------------------------------------------
        std::vector<double> Fourierortsgrenzen = {3.5, 8.3};
        std::vector<double> Dissortsgitter =
            ortsgitter(hquer, Fourierortsgrenzen, DissKordgittergroesse);

        double deltax = Dissortsgitter[1] - Dissortsgitter[0];
        std::vector<double> impulsgitter(DissKordgittergroesse);
        std::vector<double> impulsgrenzen(2);
        double deltap =
            (2 * std::acos(-1) * hquer) / (deltax * DissKordgittergroesse);
        int mstrich = static_cast<int>((DissKordgittergroesse - 1) / 2);

        impulsgrenzen[0] = 0.0 - deltap * mstrich;

        for (int i = 0; i < DissKordgittergroesse; i++) {
            impulsgitter[i] = impulsgrenzen[0] + deltap * i;
        }

        matrix<std::complex<double>> U(
            DissKordgittergroesse, DissKordgittergroesse);
        std::complex<double> eintrag;
        for (int j = 0; j < DissKordgittergroesse; j++) {
            for (int i = 0; i < DissKordgittergroesse; i++) {
                eintrag = {
                    std::cos((-1 / hquer) * (impulsgitter[j] * Dissortsgitter[i])),
                    std::sin((-1 / hquer) * impulsgitter[j] * Dissortsgitter[i])
                };
                U(i, j) = eintrag / sqrt(DissKordgittergroesse);
            }
        }

        matrix<Complex> DissTransformation = U.adjungiert();

        std::vector<double> dissvector_t0_bq, dissvector_tende_bq;
        std::vector<double> dissvector_t0_Impulsbasis_bq;
        std::vector<double> dissvector_tende_Impulsbasis_bq;

        produktverteilungen(
            psi0, DissKordgittergroesse, strideDiss, DissTransformation,
            dissvector_t0_bq, dissvector_t0_Impulsbasis_bq);
        produktverteilungen(
            psit, DissKordgittergroesse, strideDiss, DissTransformation,
            dissvector_tende_bq, dissvector_tende_Impulsbasis_bq);

        // -------------------------------------------------------------
        // Winkelkoordinate: Ortsbasis und Legendre-Basis
        // -------------------------------------------------------------
        matrix<double> Winkelortsgitter = inixlegendre(Winkelkoordgroesse);
        std::vector<double> Winkelgitterpunkte(Winkelkoordgroesse);
        matrix<double> LegendreDVRBasis(Winkelkoordgroesse, Winkelkoordgroesse);
        Winkelortsgitter.sydiag(Winkelgitterpunkte, LegendreDVRBasis);

        matrix<std::complex<double>> LegendreDVRBasis_complex =
            LegendreDVRBasis.als_complex();
        matrix<Complex> WinkelTransformation =
            LegendreDVRBasis_complex.adjungiert();

        std::vector<double> winkelvector_t0_bq, winkelvector_tende_bq;
        std::vector<double> winkelvector_t0_Legendrebasis_bq;
        std::vector<double> winkelvector_tende_Legendrebasis_bq;

        produktverteilungen(
            psi0, Winkelkoordgroesse, strideWinkel, WinkelTransformation,
            winkelvector_t0_bq, winkelvector_t0_Legendrebasis_bq);
        produktverteilungen(
            psit, Winkelkoordgroesse, strideWinkel, WinkelTransformation,
            winkelvector_tende_bq, winkelvector_tende_Legendrebasis_bq);

        // -------------------------------------------------------------
        // Ausgabe: Basisindex i, Besetzung bei t0, Besetzung bei tEnde
        // -------------------------------------------------------------
        schreibeVerteilung(
            "Produktverteilung_NOAbstandskoord_Ortsbasis.dat",
            novector_t0_bq, novector_tende_bq);

        schreibeVerteilung(
            "Produktverteilung_NOAbstandskoord_HObasis.dat",
            novector_t0_HOeigen_bq, novector_tende_HOeigen_bq);

        schreibeVerteilung(
            "Produktverteilung_DissAbstandskoord_ortsbasis.dat",
            dissvector_t0_bq, dissvector_tende_bq);

        schreibeVerteilung(
            "Produktverteilung_DissAbstandskoord_impulsbasis.dat",
            dissvector_t0_Impulsbasis_bq, dissvector_tende_Impulsbasis_bq);

        schreibeVerteilung(
            "Produktverteilung_Winkelkoord_ortsbasis.dat",
            winkelvector_t0_bq, winkelvector_tende_bq);

        schreibeVerteilung(
            "Produktverteilung_Winkelkoord_legendrebasis.dat",
            winkelvector_t0_Legendrebasis_bq,
            winkelvector_tende_Legendrebasis_bq);

        std::cout << "Sechs Verteilungsdateien geschrieben.\n";
        return 0;
    }
    catch (const std::exception& fehler) {
        std::cerr << "Fehler: " << fehler.what() << '\n';
        return 1;
    }
}
