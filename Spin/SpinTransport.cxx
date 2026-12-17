#include "SpinTransport.h"

#include <fstream>
#include <sstream>
#include <iostream>
#include <stdexcept>
#include <cmath>
#include <vector>
#include <string>


// ------------------------------------------------------------
// Helper functions for 3D vector operations
// ------------------------------------------------------------
namespace {

    struct Vector3 {
        double x;
        double y;
        double z;
    };
    // Standard 3D vector cross product
    Vector3 Cross(const Vector3& a, const Vector3& b)
    {
        return {
            a.y*b.z - a.z*b.y,
            a.z*b.x - a.x*b.z,
            a.x*b.y - a.y*b.x
        };
    }
    // Standard 3D vector dot product
    double Dot(const Vector3& a, const Vector3& b)
    {
        return a.x*b.x + a.y*b.y + a.z*b.z;
    }

    double Magnitude(const Vector3& v)
    {
        return std::sqrt(Dot(v, v));
    }

    Vector3 Normalize(const Vector3& v)
    {
        double mag = Magnitude(v);
        if (mag < 1.0e-12) {
            throw std::runtime_error(
                "Cannot normalize a zero-length vector."
            );
        }
        return {
            v.x / mag,
            v.y / mag,
            v.z / mag
        };
    }
}


// Constructor: load coefficients from file
SpinTransport::SpinTransport(const std::string& filename)
{
    std::ifstream infile(filename);

    if (!infile.is_open()) {
        throw std::runtime_error(
            "Cannot open coefficient file: " + filename
        );
    }

    std::string line;

    while (std::getline(infile, line)) {

        // Skip empty lines
        if (line.empty()) continue;

        // Skip comments
        if (line[0] == '#') continue;

        // Parse numerical values
        std::istringstream iss(line);

        std::vector<double> values;
        double value;

        while (iss >> value) {
            values.push_back(value);
        }

        // Skip metadata lines (e.g. 15 and 21)
        if (values.size() == 1) continue;

        // Each coefficient row must have 14 values
        if (values.size() != 14) {
            throw std::runtime_error(
                "Unexpected coefficient file format."
            );
        }

        SpinTerm term;

        // First nine columns: matrix coefficients
        for (int a = 0; a < 3; a++) {
            for (int b = 0; b < 3; b++) {

                term.C[a][b] = values[3*a + b];

            }
        }

        // Last five columns: polynomial exponents
        term.i = static_cast<int>(values[9]);
        term.j = static_cast<int>(values[10]);
        term.k = static_cast<int>(values[11]);
        term.l = static_cast<int>(values[12]);
        term.m = static_cast<int>(values[13]);

        // Store this polynomial term
        fTerms.push_back(term);

    }

    infile.close();

    std::cout << "Loaded "
              << fTerms.size()
              << " spin transport terms."
              << std::endl;
}

// Calculate the spin transport matrix M (must provide xptar, yptar, ytar, p, xtar)
TMatrixD SpinTransport::CalculateM(
    double xptar,
    double yptar,
    double ytar,
    double p,
    double xtar
)
{
    if (p == 0.0) { // Safety/Sanity Check: momentum cannot be zero
        throw std::runtime_error(
            "Momentum cannot be zero in CalculateM()."
        );
    }

    // Initialize the 3x3 spin transport matrix
    TMatrixD M(3,3);
    M.Zero();

    // Loop over all polynomial terms
    for (const auto& term : fTerms) {

        // Calculate the polynomial monomial
        double monomial =
            std::pow(xptar, term.i) *
            std::pow(yptar, term.j) *
            std::pow(ytar, term.k) *
            std::pow(1.0/p, term.l) *
            std::pow(xtar, term.m);

        // Add this term to each matrix element
        for (int a = 0; a < 3; a++) {
            for (int b = 0; b < 3; b++) {

                M(a,b) += term.C[a][b] * monomial;

            }
        }
    }

    return M;
}


// Calculate R1: reaction plane -> target TRANSPORT
TMatrixD SpinTransport::CalculateR1(
    double xptar,
    double yptar,
    double theta
)
{
    // Unit beam momentum vector in target TRANSPORT coordinates
    Vector3 khat = {
        0.0,
        std::sin(theta),
        std::cos(theta)
    };

    // Unit momentum-transfer vector in target TRANSPORT coordinates
    Vector3 qhat = Normalize({
        xptar,
        yptar,
        1.0
    });

    // Reaction-plane longitudinal axis
    Vector3 lhat = qhat;

    // Reaction-plane normal axis
    Vector3 nhat = Normalize(Cross(qhat, khat));

    // Reaction-plane transverse axis
    Vector3 that = Normalize(Cross(nhat, lhat));

    // Build R1 with basis vectors as COLUMNS
    TMatrixD R1(3,3);

    R1(0,0) = that.x;
    R1(1,0) = that.y;
    R1(2,0) = that.z;

    R1(0,1) = nhat.x;
    R1(1,1) = nhat.y;
    R1(2,1) = nhat.z;

    R1(0,2) = lhat.x;
    R1(1,2) = lhat.y;
    R1(2,2) = lhat.z;

    return R1;
}


// Calculate R2: focal-plane TRANSPORT -> track-comoving
TMatrixD SpinTransport::CalculateR2(
    double xpfp,
    double ypfp
)
{
    // Fixed x-axis of the TRANSPORT coordinate system
    Vector3 xtransport = {
        1.0,
        0.0,
        0.0
    };

    // Local z-axis follows the proton track
    Vector3 zhat = Normalize({
        xpfp,
        ypfp,
        1.0
    });

    // Local y-axis
    Vector3 yhat = Normalize(
        Cross(zhat, xtransport)
    );

    // Local x-axis
    Vector3 xhat = Normalize(
        Cross(yhat, zhat)
    );

    // Build R2 with basis vectors as ROWS
    TMatrixD R2(3,3);

    R2(0,0) = xhat.x;
    R2(0,1) = xhat.y;
    R2(0,2) = xhat.z;

    R2(1,0) = yhat.x;
    R2(1,1) = yhat.y;
    R2(1,2) = yhat.z;

    R2(2,0) = zhat.x;
    R2(2,1) = zhat.y;
    R2(2,2) = zhat.z;

    return R2;
}


// Calculate S = R2 * M * R1
TMatrixD SpinTransport::CalculateS(
    double xptar,
    double yptar,
    double ytar,
    double p,
    double xtar,
    double xpfp,
    double ypfp,
    double theta
)
{
    TMatrixD M  = CalculateM(
        xptar, yptar, ytar, p, xtar
    );

    TMatrixD R1 = CalculateR1(
        xptar, yptar, theta
    );

    TMatrixD R2 = CalculateR2(
        xpfp, ypfp
    );

    // ROOT matrix multiplication
    TMatrixD S = R2 * M * R1;

    return S;
}
