#ifndef SPINTRANSPORT_H
#define SPINTRANSPORT_H

#include <string>
#include <vector>

#include "TMatrixD.h"

// One row of the spin transport coefficient file
struct SpinTerm {

    double C[3][3];

    int i, j, k, l, m;

};


class SpinTransport {

public:

    // Constructor: load coefficients
    SpinTransport(const std::string& filename);

    // Calculate spin transport matrix
    TMatrixD CalculateM(
        double xptar,
        double yptar,
        double ytar,
        double p,
        double xtar
    );

    // Calculate reaction-plane -> target TRANSPORT rotation
    TMatrixD CalculateR1(
        double xptar,
        double yptar,
        double theta
    );

    // Calculate focal-plane TRANSPORT -> track-comoving rotation
    TMatrixD CalculateR2(
        double xpfp,
        double ypfp
    );

    // Calculate the complete spin transport matrix
    // S = R2 * M * R1
    TMatrixD CalculateS(
        double xptar,
        double yptar,
        double ytar,
        double p,
        double xtar,
        double xpfp,
        double ypfp,
        double theta
    );

private:

    // Store all polynomial terms
    std::vector<SpinTerm> fTerms;

};

#endif