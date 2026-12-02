#include "non_ideal_mhd_effect.hpp"

// ########################################################################### //
// class DustState
// ########################################################################### //

void DustState::AllocateArrays() {
    if (is_allocate_arrays_ == true) {
        std::cout << "DustState is already allocated" << std::endl;
        return;
    }

    if (nbin_ == 0) {
        std::cout << "DustState : nbin = 0" << std::endl;
        return;
    }

    ad_.Resize(nbin_);
    sd_.Resize(nbin_);
    md_.Resize(nbin_);
    nd_.Resize(nbin_);
    Zd_.Resize(nbin_);
    tau_.Resize(nbin_);
    Omega_I_.Resize(nbin_);
    J_I_0_.Resize(nbin_);

    is_allocate_arrays_ = true;
}


void DustState::AllocateArrays(const int nbin) {
    if (is_allocate_arrays_ == true) {
        std::cout << "DustState is already allocated" << std::endl;
        return;
    }

    nbin_ = nbin;

    AllocateArrays();
}


void DustState::DeleteArrays() {
    if (is_allocate_arrays_ == false) {
        return;
    }
    is_allocate_arrays_ = false;
}

double DustState::GetTotalNeutralDustNumberDensity() const {
    const double eps = eps_, eps_inv = 1.0 / eps_;
    const double coef_dZ2 = (1.0 - psi_) / (2.0 - psi_);
    double nd0 = 0.0;

    for (int i = 0; i < nbin_; ++i) {
        const double Xi = Omega_I_[i] * (eps + eps_inv) + 1.0;
        const double nd0_low = nd_[i] / Xi;
        const double Zd_high = psi_ * tau_[i];
        const double dZ2 = coef_dZ2 * tau_[i];
        const double nd0_high = 0.0; //(nd_[i] / std::sqrt(2.0*M_PI*dZ2)) * std::exp(-0.5*Zd_[i]*Zd_[i] / dZ2);
        // nd0_high = (nd_[i] / std::sqrt(2.0*M_PI*dZ2)) * std::exp(-0.5*Zd_high*Zd_high / dZ2);
        nd0 += nd0_low + nd0_high;
    }

    return nd0;
}

double DustState::GetTotalPositivelySingleChargedDustNumberDensity() const {
    const double eps = eps_, eps_inv = 1.0 / eps_;
    const double coef_dZ2 = (1.0 - psi_) / (2.0 - psi_);
    double ndp1 = 0;

    for (int i = 0; i < nbin_; ++i) {
        const double Xi = Omega_I_[i] * (eps + eps_inv) + 1.0;
        const double ndp1_low = eps * Omega_I_[i] * nd_[i] / Xi;
        const double Zd_high = psi_ * tau_[i];
        const double dZ2 = coef_dZ2 * tau_[i];
        const double ndp1_high = 0.0; // (nd_[i] / std::sqrt(2.0*M_PI*dZ2)) * std::exp(- 0.5*(1.0 -Zd_high)*(1.0 - Zd_high) / dZ2);
        ndp1 += ndp1_low + ndp1_high;
    }

    return ndp1;
}

double DustState::GetTotalNegativelySingleChargedDustNumberDensity() const {
    const double eps = eps_, eps_inv = 1.0 / eps_;
    const double coef_dZ2 = (1.0 - psi_) / (2.0 - psi_);
    double ndm1 = 0;

    for (int i = 0; i < nbin_; ++i) {
        const double Xi = Omega_I_[i] * (eps + eps_inv) + 1.0;
        const double ndm1_low = eps_inv * Omega_I_[i] * nd_[i] / Xi;
        const double Zd_high = psi_ * tau_[i]; 
        const double dZ2 = coef_dZ2 * tau_[i];
        const double ndm1_high = 0.0; //(nd_[i] / std::sqrt(2.0*M_PI*dZ2)) * std::exp(- 0.5*(-1.0 -Zd_high)*(-1.0 - Zd_high) / dZ2);
        ndm1 += ndm1_low + ndm1_high;
    }

    return ndm1;
}


// ########################################################################### //
// class CalculationOfIonizationDegree
// ########################################################################### //

CalculationOfIonizationDegree::CalculationOfIonizationDegree() { }


CalculationOfIonizationDegree::~CalculationOfIonizationDegree() { }


void CalculationOfIonizationDegree::SetParameters(
    const double gas_number_density,
    const double temperature,
    const double ionization_rate,
    DustState *pdust
) {
    ng_ = gas_number_density;
    T_ = temperature;
    zeta_ = ionization_rate;
    SetIonizationRate(ionization_rate);
    pdust_ = pdust;

    // thermal velocity
    ui_ = std::sqrt(8.0 * constants::kBoltzmannConstant * T_ / (M_PI * kMassIon));
    ue_ = std::sqrt(8.0 * constants::kBoltzmannConstant * T_ / (M_PI * kMassElectron));

    // gas-phase recombination rate
    beta_ = CalculateGasPhaseRecombinationRateCoefficient(T_);

    CalculateDustStateParameters();

    return;
}


void CalculationOfIonizationDegree::SetGasNumberDensity(const double gas_number_density) {
    ng_ = gas_number_density;
}


void CalculationOfIonizationDegree::SetTemperature(const double temperature) {
    T_ = temperature;

    // thermal velocity
    ui_ = std::sqrt(8.0 * constants::kBoltzmannConstant * T_ / (M_PI * kMassIon));
    ue_ = std::sqrt(8.0 * constants::kBoltzmannConstant * T_ / (M_PI * kMassElectron));

    // gas-phase recombination rate
    beta_ = CalculateGasPhaseRecombinationRateCoefficient(T_);

    // dust
    CalculateDustStateParameters();
}


void CalculationOfIonizationDegree::SetIonizationRate(const double ionization_rate) {
    // ionization rate (see Okuzumi 2009 3.1.2)
    const double xH2 = 0.5, xHe = 9.75e-2;
    double zetaH2 = 0.97 * ionization_rate * xH2;
    double zetaHe = 0.84 * ionization_rate * xHe;
    double zetaH  = 0.03 * ionization_rate * xH2;
    zeta_ = zetaH2 + zetaHe + zetaH;
    return;
}


void CalculationOfIonizationDegree::SetDustState(DustState *pdust) {
    pdust_ = pdust;
    CalculateDustStateParameters();
    return;
}


void CalculationOfIonizationDegree::CalculateDustStateParameters() {
    if (pdust_->IsAllocateArrays() == false) {
        std::cerr << __func__ <<  " : DustState is not allocated" << std::endl;
        return;
    }

    const int nbin = pdust_->nbin_;
    pdust_->nd_total_ = 0.0;
    for (int i = 0; i < nbin; ++i) {
        pdust_->Zd_[i] = 0.0;
        pdust_->tau_[i] = pdust_->ad_[i] * constants::kBoltzmannConstant * T_ / (constants::kChargeUnit * constants::kChargeUnit);
        pdust_->J_I_0_[i] = 1.0 + std::sqrt(M_PI / (2.0 * pdust_->tau_[i]));
        const double J_I_m1 = (1.0 + 1.0 / pdust_->tau_[i])  * (1.0 + std::sqrt(2.0 / (pdust_->tau_[i] + 2.0)));
        pdust_->Omega_I_[i] = pdust_->J_I_0_[i] / J_I_m1;
        pdust_->nd_total_ += pdust_->nd_[i];
    }

    return;
}


double CalculationOfIonizationDegree::CalculatePsi(const double eps) const {
    int iter = 0;
    const int iter_max = 100;
    const double tol = 1.0e-7;
    double psi = 0.0;

    while (1) {
        iter++;
        const double f = std::exp(psi) - eps * (1.0 - psi);
        const double df = std::exp(psi) + eps;
        const double psi_old = psi;
        psi = psi_old - f / df;
        const double err = std::abs(psi - psi_old);

        if (err < tol) break;

        if (iter == iter_max) {
            std::cerr << __func__  << " warning : iter_max : eps = " << eps << std::endl;
            break;
        }
    }

    return psi;
}


void CalculationOfIonizationDegree::CalculateIonizationDegree(GasChargeState *pgcs) {
    const int max_iter = 100;
    const double prec  = 1.0e-7;
    const int nbin = pdust_->nbin_;

    int iter = 0;

    const double inv_ndtotal = 1.0 / pdust_->nd_total_;

    const double Ai = ue_ * kSe * pdust_->nd_total_ / (2.0 * beta_);
    const double Bi = 4.0 * beta_ * zeta_ * ng_ / (kSi * ui_ * kSe * ue_ * pdust_->nd_total_ * pdust_->nd_total_);

    const double Ae = ui_ * kSi * pdust_->nd_total_ / (2.0 * beta_);
    const double Be = Bi; //4.0 * beta_ * zeta_ * ng_ / (SI * ui_ * SE * ue_ * pdust_->nd_total_ * pdust_->nd_total_);

    // initial guess eps (asukMassElectron ni = ne)
    double eps = kSi * ui_ / (kSe * ue_);  // TO2022 eq.(8) 
    double eps_old = 0.0;

    double psi, ne, ni;
    
    while (1) {
        iter++;

        // calculate psi, dpsi
        psi = CalculatePsi(eps);
        const double dpsi_deps = (1.0 - psi) / (eps + std::exp(psi));

        // calculate kMassElectronan Z, Ji, Je and dZ_eps, dJi_deps, dJe_deps 
        double Z_mean    = 0.0;
        double dZ_mean   = 0.0;
        double sdi_mean  = 0.0;
        double sde_mean  = 0.0;
        double dsdi_mean = 0.0;
        double dsde_mean = 0.0;
        double eps_inv   = 1.0 / eps;

        // ion-dust/electorn-dust collsion cross section for high tau case
        const double Ji_high  = 1.0 - psi;      // TO2022 eq.(27)
        const double Je_high  = std::exp(psi);  // TO2022 eq.(28)
        const double dJi_high = - dpsi_deps;
        const double dJe_high = std::exp(psi) * dpsi_deps;

        for (int i = 0; i < nbin; ++i) {
            const double Xi  = pdust_->Omega_I_[i] * (eps + eps_inv) + 1.0;  // TO2022 eq.(16)
            const double dXi = pdust_->Omega_I_[i] * (1.0 - eps_inv * eps_inv);

            // dust charge number
            const double Z_low = pdust_->Omega_I_[i] * (eps - eps_inv) / Xi;  // TO2022 eq.(17)
            const double Z_high = psi * pdust_->tau_[i];                      // TO2022 eq.(24)
            pdust_->Zd_[i] = Z_low + Z_high;                                  // TO2022 eq.(29)
            Z_mean += pdust_->Zd_[i] * pdust_->nd_[i];

            const double dZ_low = - pdust_->Omega_I_[i] * dXi * (eps - eps_inv) / (Xi*Xi) + pdust_->Omega_I_[i] * (1.0 + eps_inv * eps_inv) / Xi;
            const double dZ_high = dpsi_deps * pdust_->tau_[i];
            const double dZ = dZ_low + dZ_high;
            dZ_mean += dZ * pdust_->nd_[i];

            // ion-dust/electorn-dust collsion cross section
            const double Ji_low = pdust_->J_I_0_[i] * (1.0 + eps_inv) / Xi;  // TO2022 eq.(18)
            const double Ji     = Ji_low + Ji_high;                          // TO2022 eq.(30)
            const double Je_low = pdust_->J_I_0_[i] * (1.0 + eps) / Xi;      // TO2022 eq.(19)
            const double Je     = Je_low + Je_high;                          // TO2022 eq.(31)

            sdi_mean += pdust_->sd_[i] * pdust_->nd_[i] * Ji;
            sde_mean += pdust_->sd_[i] * pdust_->nd_[i] * Je;

            const double dJi_low = - pdust_->J_I_0_[i] * dXi * (1.0 + eps_inv) / (Xi*Xi) - pdust_->J_I_0_[i] * eps_inv * eps_inv / Xi;
            const double dJi     = dJi_low + dJi_high;
            const double dJe_low = - pdust_->J_I_0_[i] * dXi * (1.0 + eps) / (Xi*Xi) + pdust_->J_I_0_[i] / Xi;
            const double dJe     = dJe_low + dJe_high;

            dsdi_mean += pdust_->sd_[i] * pdust_->nd_[i] * dJi;
            dsde_mean += pdust_->sd_[i] * pdust_->nd_[i] * dJe;
        }

        Z_mean    *= inv_ndtotal;
        dZ_mean   *= inv_ndtotal;
        sdi_mean  *= inv_ndtotal;
        sde_mean  *= inv_ndtotal;
        dsdi_mean *= inv_ndtotal;
        dsde_mean *= inv_ndtotal;

        // calculate ni, ne, dni_deps, dne_deps
        ni = Ai * sde_mean * (std::sqrt(1.0 + Bi / (sde_mean * sdi_mean)) - 1.0);  // TO2022 eq.(32)
        ne = Ae * sdi_mean * (std::sqrt(1.0 + Be / (sde_mean * sdi_mean)) - 1.0);  // TO2022 eq.(33)

        const double dni = ni * dsde_mean / sde_mean 
              - 0.5 * Ai * Bi * (dsdi_mean + (sdi_mean/sde_mean)*dsde_mean) 
                / (dsdi_mean*dsdi_mean * std::sqrt(1.0 + Bi / (sde_mean*sdi_mean)));

        const double dne = ne * dsdi_mean / sdi_mean 
              - 0.5 * Ae * Be * (dsde_mean + (sde_mean/sdi_mean)*dsdi_mean) 
                / (dsde_mean*dsde_mean * std::sqrt(1.0 + Be / (sde_mean*sdi_mean)));

        // calculate feps, df_deps
        const double f  = ni  - ne  + Z_mean  * pdust_->nd_total_;  // TO2022 eq.(34)
        const double df = dni - dne + dZ_mean * pdust_->nd_total_;

        // update eps
        eps_old = eps;
        eps = eps_old - f / df;
        if (std::isnan(eps)) {
            std::cerr << __func__  << " warning : eps is nan : iter = " << iter << std::endl;
            break;
        }

        // convergence check
        double err_eps = std::abs(eps - eps_old);
        if (err_eps < prec) break;
        if (iter == max_iter) {
            std::cerr << __func__  << " warning : max_iter = " << max_iter << " : eps = " << eps << std::endl;
            break;
        }

    } // end while

    pgcs->ne_    = ne;
    pgcs->ni_    = ni;
    pdust_->psi_ = psi;
    pdust_->eps_ = eps;

    return;
}


// ############################################################################################################ //
// class NonIdealMHDeffects
// ############################################################################################################ // 


NonIdealMHDeffects::NonIdealMHDeffects() {
    xH2_ = 0.5;
    xHe_ = 0.0975;
    sigmavH2_coef_ = 2.81e-9 * std::sqrt(kPolarizabilityH2);  // Pinto and Galli 2008, eq.(A.5)
    sigmavHe_coef_ = 2.81e-9 * std::sqrt(kPolarizabilityHe);  // Pinto and Galli 2008, eq.(A.5)
    sigmavd_coef_  = 1.3 * std::sqrt(128.0 * constants::kBoltzmannConstant / (9.0 * M_PI));  // Pinto and Galli 2008, eq.(25)
}


NonIdealMHDeffects::~NonIdealMHDeffects() { }


void NonIdealMHDeffects::CalculateResistivity(
    const double ng,
    const double T,
    const double B,
    const GasChargeState *pgcs,
    const DustState *pdust
) {
    const int nbin = pdust->nbin_;
    const double nH = (constants::kMeanMolecularWeight / 1.4) * ng; // convert nH (hydrogen nuclrei number density) to ng (number density of gas particles)
    const double rho_H2 = kMassH2 * xH2_ * nH;
    const double rho_He = kMassHe * xHe_ * nH;
    const double sqrtT = std::sqrt(T);
    const double logT = std::log(T);
    const double sigmavd_coef = sigmavd_coef_ * sqrtT;
    const double cB = constants::kSpeedOfLight / B;

    double sigma_eH2, sigma_eHe, sigma_iH2, sigma_iHe, sigma_dH2, sigma_dHe;
    double tauH2inv, tauHeinv, tau, omega_cyc, reduced_mass, beta, Z, dZ2, ndZ, Xi, eps, eps_inv;

    /* 
        electron, sigmav from Pinto & Galli (2008) table1
    */
    Z = -1.0;
    // electron - H2
    sigma_eH2 = 1.0e-9 * sqrtT * (0.535 + 0.203*logT - 0.136*logT*logT + 0.050*std::pow(logT, 3.0));
    // sigma_eH2 = 1.0e-15 * std::sqrt(8.0 * cst::BOLTZMANN_CONSTANT * T / (M_PI * kMassElectron));
    tauH2inv  = sigma_eH2 * rho_H2 / (kMassElectron + kMassH2);
    // electron - He
    sigma_eHe = 1.0e-9 * 0.428 * sqrtT;
    tauHeinv  = sigma_eHe * rho_He / (kMassElectron + kMassHe);
    // tau, cyclotron freq
    tau       = 1.0 / (tauH2inv + tauHeinv);
    omega_cyc = Z * constants::kChargeUnit * B /(kMassElectron * constants::kSpeedOfLight);
    // hall parameter
    beta      = tau * omega_cyc;
    // conductivity 
    cond_.sigmaO_e_ =   cB * Z * constants::kChargeUnit * pgcs->ne_ * beta;
    cond_.sigmaH_e_ = - cB * Z * constants::kChargeUnit * pgcs->ne_ * beta*beta / (1.0 + beta*beta);
    cond_.sigmaP_e_ =   cB * Z * constants::kChargeUnit * pgcs->ne_ * beta / (1.0 + beta*beta);

    /* 
        ion (Mg+), sigmav from Pinto & Galli (2008) Appendix (A.5)
    */
    Z = 1.0;
    // collision with H2
    reduced_mass = kMassIon * kMassH2 / (kMassIon + kMassH2);
    sigma_iH2    = sigmavH2_coef_ / std::sqrt(reduced_mass / constants::kProtonMass);
    tauH2inv     = sigma_iH2 * rho_H2 / (kMassIon + kMassH2);
    // collision with He
    reduced_mass = kMassIon * kMassHe / (kMassIon + kMassHe);
    sigma_iHe    = sigmavHe_coef_ / std::sqrt(reduced_mass / constants::kProtonMass);
    tauHeinv     = sigma_iHe * rho_He / (kMassIon + kMassHe);
    // tau (collision(drag) time), cyclotron freq
    tau          = 1.0 / (tauH2inv + tauHeinv);
    omega_cyc    = Z * constants::kChargeUnit * B /(kMassIon * constants::kSpeedOfLight);
    // hall parameter
    beta         = tau * omega_cyc;
    // conductivity
    cond_.sigmaO_i_ =   cB * Z * constants::kChargeUnit * pgcs->ni_ * beta;
    cond_.sigmaH_i_ = - cB * Z * constants::kChargeUnit * pgcs->ni_ * beta*beta / (1.0 + beta*beta);
    cond_.sigmaP_i_ =   cB * Z * constants::kChargeUnit * pgcs->ni_ * beta / (1.0 + beta*beta);

    /*
        dust 
        The dust conductivities are separately calculated from low-temperarure and high-temperature dust size distribution and
        then summed up.
    */
    eps     = pdust->eps_;
    eps_inv = 1.0 / eps;
    cond_.sigmaO_d_ = 0.0;
    cond_.sigmaH_d_ = 0.0;
    cond_.sigmaP_d_ = 0.0;
    for (int i = 0; i < nbin; ++i) {
        // colision with H2
        sigma_dH2 = pdust->sd_[i] * sigmavd_coef / std::sqrt(kMassH2);
        tauH2inv  = sigma_dH2 * rho_H2 / (pdust->md_[i] + kMassH2);
        // collision with He
        sigma_dHe = pdust->sd_[i] * sigmavd_coef / std::sqrt(kMassHe);
        tauHeinv  = sigma_dHe * rho_He / (pdust->md_[i] + kMassHe);
        // tau
        tau       = 1.0 / (tauH2inv + tauHeinv);

        omega_cyc = constants::kChargeUnit * B / (pdust->md_[i] * constants::kSpeedOfLight);
        Xi        = pdust->Omega_I_[i] * (eps + eps_inv) + 1.0;

        /* low-temperature  (Z = -1, +1) */ 
        Z         = -1.0;
        beta      = tau * Z * omega_cyc;
        ndZ       = eps_inv * pdust->Omega_I_[i] * pdust->nd_[i] / Xi;
        cond_.sigmaO_d_ +=   cB * Z * constants::kChargeUnit * ndZ * beta;
        cond_.sigmaH_d_ += - cB * Z * constants::kChargeUnit * ndZ * beta*beta / (1.0 + beta*beta);
        cond_.sigmaP_d_ +=   cB * Z * constants::kChargeUnit * ndZ * beta / (1.0 + beta*beta);

        Z         = 1.0;
        beta      = tau * Z * omega_cyc;
        ndZ       = eps * pdust->Omega_I_[i] * pdust->nd_[i] / Xi;
        cond_.sigmaO_d_ +=   cB * Z * constants::kChargeUnit * ndZ * beta;
        cond_.sigmaH_d_ += - cB * Z * constants::kChargeUnit * ndZ * beta*beta / (1.0 + beta*beta);
        cond_.sigmaP_d_ +=   cB * Z * constants::kChargeUnit * ndZ * beta / (1.0 + beta*beta);

        /* high-temperature (Z = <Z>_high) */ 
        Z         = pdust->psi_ * pdust->tau_[i];
        beta      = tau * Z * omega_cyc;
        dZ2       = (1.0 - pdust->psi_) * pdust->tau_[i] / (2.0 - pdust->psi_);
        ndZ       = pdust->nd_[i] / std::sqrt(2.0 * M_PI * dZ2);
        cond_.sigmaO_d_ +=   cB * Z * constants::kChargeUnit * ndZ * beta;
        cond_.sigmaH_d_ += - cB * Z * constants::kChargeUnit * ndZ * beta*beta / (1.0 + beta*beta);
        cond_.sigmaP_d_ +=   cB * Z * constants::kChargeUnit * ndZ * beta / (1.0 + beta*beta);
    }

    /* total conductivity */
    cond_.sigmaO_ = cond_.sigmaO_e_ + cond_.sigmaO_i_ + cond_.sigmaO_d_;
    cond_.sigmaH_ = cond_.sigmaH_e_ + cond_.sigmaH_i_ + cond_.sigmaH_d_;
    cond_.sigmaP_ = cond_.sigmaP_e_ + cond_.sigmaP_i_ + cond_.sigmaP_d_;

    const double sigmaPerp = std::sqrt(cond_.sigmaH_*cond_.sigmaH_ + cond_.sigmaP_*cond_.sigmaP_);

    /* resistivity */
    const double cc4pi = constants::kSpeedOfLight * constants::kSpeedOfLight / (4.0*M_PI);
    res_.etaO_ = cc4pi / cond_.sigmaO_;
    res_.etaH_ = cc4pi * cond_.sigmaH_ / (sigmaPerp * sigmaPerp);
    res_.etaA_ = cc4pi * cond_.sigmaP_ / (sigmaPerp * sigmaPerp) - res_.etaO_;
}
