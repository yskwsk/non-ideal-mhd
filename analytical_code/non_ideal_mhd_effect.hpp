#ifndef NON_IDEAL_MHD_EFFECT_HPP_
#define NON_IDEAL_MHD_EFFECT_HPP_


#include "constants.hpp"
#include "array.hpp"


#include <cmath>


/* constants */
constexpr double kPolarizabilityH  = 0.667;
constexpr double kPolarizabilityH2 = 0.804;
constexpr double kPolarizabilityHe = 0.207;

// electron mass [g]
constexpr double kMassElectron = constants::kElectronMass;
// ion mean molecular weight
constexpr double kMui  = 29.0;
// ion mass [g]
constexpr double kMassIon = kMui * constants::kProtonMass;
// sticking probablity of ions
constexpr double kSi   = 1.0;
// sticking probablity of electorns
constexpr double kSe   = 0.6;

// H2 mass [g]
constexpr double kMassH2 = 2.0 * constants::kProtonMass;
// He mass [g]
constexpr double kMassHe = 4.0 * constants::kProtonMass;


/* prototype */
struct GasChargeState;
class  DustState;
class  CalculationOfIonizationDegree;
struct Conductivity;
struct Resistivity;
class  NonIdealMHDeffects;


/*
   Gas Charge State
*/
struct GasChargeState {
    // electron number density [cm^-3]
    double ne_;

    // ion number density [cm^-3]
    double ni_;
};


/*
   Dust State
*/
class DustState {
private:
    bool is_allocate_arrays_;

public:
    DustState() { is_allocate_arrays_ = false; }
    ~DustState() { DeleteArrays(); }

    bool IsAllocateArrays() const { return is_allocate_arrays_; }
    void AllocateArrays();
    void AllocateArrays(const int nbin);
    void DeleteArrays();

    double GetTotalNeutralDustNumberDensity() const;
    double GetTotalPositivelySingleChargedDustNumberDensity() const;
    double GetTotalNegativelySingleChargedDustNumberDensity() const;

    // number of bins
    int nbin_;

    // dust size [cm]
    array::Array1D<double> ad_;

    // dust cross section [cm^2]
    array::Array1D<double> sd_;

    // dust mass [g]
    array::Array1D<double> md_;

    // dust number density [cm^-3]
    array::Array1D<double> nd_;

    // dust charge number
    array::Array1D<double> Zd_;

    // the normalized temperature
    array::Array1D<double> tau_;

    // TO2022 eq.(15)
    array::Array1D<double> Omega_I_;

    // J(tau(I), nu = 0)
    array::Array1D<double> J_I_0_;

    // total dust number density [cm^-3]
    double nd_total_;

    // the parameter which determines the dust charge distribution TO2022 eq.(23) - (25)
    double psi_;

    // the ratio of ions to elecrons density
    double eps_;
};


/*
    CalculationOfIonizationDegree
    Tsukamoto and Okuzumi 2022 (TO2022)
*/
class CalculationOfIonizationDegree {
public:
    CalculationOfIonizationDegree();
    ~CalculationOfIonizationDegree();

    void SetParameters(
        const double gas_number_density,
        const double temperature,
        const double ionization_rate,
        DustState *pdust
    );
    void SetGasNumberDensity(const double gas_number_density);
    void SetTemperature(const double temperature);
    void SetIonizationRate(const double ionization_rate);
    void SetDustState(DustState *pdust);

    void CalculateIonizationDegree(GasChargeState *pgcs);

private:
    void CalculateDustStateParameters();
    double CalculateGasPhaseRecombinationRateCoefficient(double T) {
        return 2.4e-7 * std::pow(T_/300.0, -0.69);
    };
    double CalculatePsi(const double eps) const;

    // gas number density [cm^-3]
    double ng_;

    // temperature [K]
    double T_;

    // ionization rate [s^-1]
    double zeta_;

    // pointer of dust state
    DustState *pdust_;

    // thermal velocity of ion [cm s^-1]
    double ui_;

    // thermal velocity of electron [cm s^-1]
    double ue_;

    // recombination rate between ion and electron [cm3 s^-1]
    double beta_;
};


/* Conductivity */
struct Conductivity {
    // Ohmic conductivity [s^-1]
    double sigmaO_;

    // Hall conductivity [s^-1]
    double sigmaH_;

    // Pedersen conductivity [s^-1]
    double sigmaP_;

    // Ohmic conductivity of ion [s^-1]
    double sigmaO_i_;

    // Hall conductivity of ion [s^-1]
    double sigmaH_i_;

    // Pedersen conductivity pf ion [s^-1]
    double sigmaP_i_;

    // Ohmic conductivity of electron [s^-1]
    double sigmaO_e_;

    // Hall conductivity of electron [s^-1]
    double sigmaH_e_;

    // Pedersen conducvtivity of electron [s^-1]
    double sigmaP_e_;

    // Ohmic conductivity of dust [s^-1]
    double sigmaO_d_;

    // Hall conductivity of dust [s^-1]
    double sigmaH_d_;

    // Pedersen conductivity of dust [s^-1]
    double sigmaP_d_;
};


/* Resistivity */
struct Resistivity {
    // Ohmic resistivity [cm^2 s^-1]
    double etaO_;

    // Hall resistivity [cm^2 s^-1]
    double etaH_;

    // Ambipoar diffusion resistivity [cm^2 s^-1]
    double etaA_;
};


/* NonIdealMHDeffects  */
class  NonIdealMHDeffects {
public:
    NonIdealMHDeffects();
    ~NonIdealMHDeffects();

    Conductivity cond_;
    Resistivity  res_;

    void CalculateResistivity(
        const double nH,
        const double T,
        const double B,
        const GasChargeState *pgcs,
        const DustState *pdust
    );

private:
     // abundance of H2
    double xH2_;
    // abundance of He
    double xHe_;

    double sigmavH2_coef_;
    double sigmavHe_coef_;
    double sigmavd_coef_;
};


#endif /* NON_IDEAL_MHD_EFFECT_HPP_ */
