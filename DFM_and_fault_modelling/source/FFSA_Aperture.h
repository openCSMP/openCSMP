// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_FAR_FIELD_STRESS_APERTURE_APPROXIMATION_H
#define CSMP_FAR_FIELD_STRESS_APERTURE_APPROXIMATION_H

#include <limits>
#include "CSMP_definitions.h"
#include <Eigen/Dense> // Eigen library for vectorized math

namespace csmp {

/**
 * @brief Input parameters for the FFSA Aperture calculation.
 *
 * All physical parameters are expected to be Eigen::VectorXd, allowing
 * for simultaneous calculation across multiple fractures (N_frac).
 * Method parameters are strings applied to all fractures.
 *
    For example application see    'Implementation Barton&Bandis-Liem.pdf'
 */
struct FFSA_InputParameters {
    explicit FFSA_InputParameters( size_t n_fracs ) : L_(n_fracs), alpha_(n_fracs), p_f_(n_fracs), JRC_(n_fracs),
                                                      sigma_c_(n_fracs), JCS_(n_fracs), K_ni_(n_fracs), vm_factor_(n_fracs),
                                                      phi_r_(n_fracs), E_mod_(n_fracs), nu_(n_fracs), C_g_(n_fracs),
                                                      N_fractures_( static_cast<long>(n_fracs) ) {}
    FFSA_InputParameters() = default;
    
    // Far-field parameters
    // (not a number until set: ApertureFromFarFieldStress() rejects unset values)
    double sigma_H_ = std::numeric_limits<double>::quiet_NaN(); ///< Max. principal far field stress, SHmax [MPa]
    double sigma_h_ = std::numeric_limits<double>::quiet_NaN(); ///< Min. principal far field stress, Shmin [MPa]
    double beta_    = std::numeric_limits<double>::quiet_NaN(); ///< Orientation of sigma_H: angle from the y-axis, counter-clockwise [°]

   // Physical Parameters (must be of size N_frac)
    Eigen::VectorXd L_;           ///< Fracture length [m]
    Eigen::VectorXd alpha_;       ///< Originally, the fracture dip angle (here: angle of the fracture normal from the x-axis, counter-clockwise, 0-180) [°]
    Eigen::VectorXd p_f_;         ///< Ambient fluid pressure [MPa]
    Eigen::VectorXd JRC_;         ///< Joint roughness coefficient, JRC 0-20 [-]
    Eigen::VectorXd sigma_c_;     ///< Unconfined compression strength, UCS [MPa]
    Eigen::VectorXd JCS_;         ///< Joint wall compressive strength, JCS [MPa]
    Eigen::VectorXd K_ni_;        ///< Initial normal stiffness [MPa/mm], related to asperity height, hr (kn0 = (C_g * JCS) / hr)
    Eigen::VectorXd vm_factor_;   ///< Maximum possible joint closure as a fraction of the initial aperture a_0, 0 < vm_factor <= 1 [-]
    Eigen::VectorXd phi_r_;       ///< Residual friction angle [°]
    Eigen::VectorXd E_mod_;       ///< E-modulus of fractured rock [MPa]
    Eigen::VectorXd nu_;          ///< Poisson's ratio of fractured rock [-]
    Eigen::VectorXd C_g_;         ///< Proportionality between displacement and shear stress [-]
    
    // Optional parameter, may be empty or size N_frac
    Eigen::VectorXd M_;           ///< Damage coefficient (optional) [-]
    Eigen::VectorXd sigma_EFF_;   ///< sigma_eff for mobilization calculations (optional) [MPa]

    // Method Parameters (strings)
    std::string method_displacement_;    ///< Method for shear displacement ('mob', 'old')
    std::string method_dilation_;        ///< Method for shear dilation ('integrate', 'integrate_pos', 'last')
    std::string method_peak_displacement_; ///< Method for peak displacement ('Barton', 'Asadollahi')
    std::string method_sigma_eff_;       ///< Method for sigma_EFF calculation ('end', 'onset', 'mean', 'value')

    long N_fractures_ = 0; ///< Number of fractures (derived from vector size)
};



/**
 * @brief Structure holding the detailed debug and intermediate calculation results.
 *
 * All members are Eigen::VectorXd of size N_frac.
 */
struct FFSA_DebugResults {
    // Calculated Stress State
    Eigen::VectorXd sigma_H_;
    Eigen::VectorXd sigma_h_;
    Eigen::VectorXd beta_;
    Eigen::VectorXd p_f_;
    Eigen::VectorXd sigma_n_;
    Eigen::VectorXd sigma_s_;
    Eigen::VectorXd sigma_eff_;
    Eigen::VectorXd sigma_EFF_;

    // Normal Closure
    Eigen::VectorXd JRC_;
    Eigen::VectorXd JCS_;
    Eigen::VectorXd sigma_c_;
    Eigen::VectorXd a_0_;         ///< Initial aperture [mm]
    Eigen::VectorXd vm_factor_;
    Eigen::VectorXd v_m_;
    Eigen::VectorXd K_ni_;
    Eigen::VectorXd delta_n_;     ///< Normal closure [mm]

    // Shear Displacement
    Eigen::VectorXd phi_r_;
    Eigen::VectorXd E_mod_;
    Eigen::VectorXd nu_;
    Eigen::VectorXd C_g_;
    Eigen::VectorXd G_;
    Eigen::VectorXd K_s_;
    Eigen::VectorXd delta_s_;     ///< Shear displacement [mm]
    Eigen::VectorXd phi_s_mob_;   ///< Mobilized friction angle [°]

    // Shear Dilation & Aperture
    Eigen::VectorXd delta_peak_;
    Eigen::VectorXd JRC_mob_;     ///< Mobilized JRC [-]
    Eigen::VectorXd M_;
    Eigen::VectorXd phi_d_mob_;   ///< Mobilized dilation angle [°]
    Eigen::VectorXd delta_d_;     ///< Shear dilation [mm]
    Eigen::VectorXd a_;           ///< Final aperture [mm]
    Eigen::VectorXd k_;           ///< Permeability factor [m^2]
    Eigen::VectorXi tensile_opening_; ///< 1 if the effective normal stress is tensile (no Barton-Bandis closure / shear analysis; a = a_0), else 0

    /**
     * @brief Constructor to initialize all Eigen vectors to a specific size.
     * @param size The number of fractures (N_frac).
     */
    FFSA_DebugResults(long size) {
        sigma_H_.resize(size); sigma_h_.resize(size); beta_.resize(size); p_f_.resize(size);
        sigma_n_.resize(size); sigma_s_.resize(size); sigma_eff_.resize(size); sigma_EFF_.resize(size);
        JRC_.resize(size); JCS_.resize(size); sigma_c_.resize(size); a_0_.resize(size);
        vm_factor_.resize(size); v_m_.resize(size); K_ni_.resize(size); delta_n_.resize(size);
        phi_r_.resize(size); E_mod_.resize(size); nu_.resize(size); C_g_.resize(size);
        G_.resize(size); K_s_.resize(size); delta_s_.resize(size); phi_s_mob_.resize(size);
        delta_peak_.resize(size); JRC_mob_.resize(size); M_.resize(size); phi_d_mob_.resize(size);
        delta_d_.resize(size); a_.resize(size); k_.resize(size); tensile_opening_ = Eigen::VectorXi::Zero(size);
    }
};




/**
 * @brief Main class for calculating fracture aperture based on
 * Far-Field Stress Approximation (FFSA) methodology.
 *
 * This class encapsulates the logic from FFSA_Aperture.m and its helper functions.
 */
class FFSA_FractureAperture {
public:
    /**
     * @brief Calculates the shear dilation, displacement, and final aperture for a set of fractures.
     *
     * @param params Input structure containing all required fracture and method parameters.
     * @return std::pair<Eigen::MatrixXd, FFSA_DebugResults> A pair containing:
     * - Matrix of results [a_0, delta_n, delta_s, delta_d, a] (N_frac x 5) [mm].
     * - Detailed debug structure with all intermediate variables.
     */
    std::pair<Eigen::MatrixXd, FFSA_DebugResults> ApertureFromFarFieldStress( const FFSA_InputParameters& params );

private:
    // Constants
    static constexpr double PI = 3.14159265358979323846; ///< Pi constant
    static constexpr double DEG_TO_RAD = PI / 180.0;     ///< Degrees to Radians conversion

    /**
     * @brief C++ implementation of MATLAB's `tand(x)` - tangent of x in degrees.
     * @param x Angle in degrees.
     * @return Tangent of x.
     */
    double TanDeg(double x) const {
        return std::tan(x * DEG_TO_RAD);
    }

    /**
     * @brief C++ implementation of MATLAB's `cosd(x)` - cosine of x in degrees.
     * @param x Angle in degrees.
     * @return Cosine of x.
     */
    double CosDeg(double x) const {
        return std::cos(x * DEG_TO_RAD);
    }

    /**
     * @brief C++ implementation of MATLAB's `sind(x)` - sine of x in degrees.
     * @param x Angle in degrees.
     * @return Sine of x.
     */
    double SinDeg(double x) const {
        return std::sin(x * DEG_TO_RAD);
    }

    /**
     * @brief Performs 1D linear interpolation (similar to MATLAB's `interp1`).
     *
     * @param x Vector of query points.
     * @param x_data Fixed known x-coordinates of data points.
     * @param y_data Fixed known y-coordinates of data points.
     * @return Eigen::VectorXd Vector of interpolated values at query points x.
     */
    Eigen::VectorXd LinearInterpolation(const Eigen::VectorXd& x,
                                   const std::vector<double>& x_data,
                                   const std::vector<double>& y_data) const;


    /**
     * @brief Calculates the Mobilized Joint Roughness Coefficient (JRC_mob).
     *
     * Implements logic from FFSA_JRCmob.m.
     *
     * @param d_by_dpeak Ratio shear displacement to peak shear displacement [-].
     * @param sigma_n Normal stress [MPa].
     * @param JRC (Peak) Joint roughness coefficient [-].
     * @param JCS Joint wall compressive strength [MPa].
     * @param phi_r Residual friction angle [°].
     * @return Eigen::VectorXd Vector of Mobilized JRC values [-].
     */
    Eigen::VectorXd MobilisedJRC(const Eigen::VectorXd& d_by_dpeak, double sigma_n, double JRC, double JCS, double phi_r) const;


    /**
     * @brief Calculates the shear displacement (delta_s) and mobilized friction angle.
     *
     * Implements logic from FFSA_ShearDisplacement.m.
     *
     * @param sigma_s Shear stress [MPa].
     * @param K_s Shear stiffness of fracture [MPa/mm].
     * @param delta_peak Peak shear displacement [mm].
     * @param JRC Joint roughness coefficient [-].
     * @param JCS Joint wall compressive strength [MPa].
     * @param sigma_eff Effective normal stress (for tau) [MPa].
     * @param sigma_EFF Effective normal stress (for JRC_mob & phi_s_mob) [MPa].
     * @param phi_r Residual friction angle [°].
     * @param method Method to calculate shear displacement ('mob' or 'old').
     * @return std::tuple<double, double, double> A tuple containing:
     * - delta_s: Shear displacement [mm].
     * - JRC_mob: Mobilized joint roughness coefficient [-].
     * - phi_s_mob: Mobilized friction angle [°].
     */
    std::tuple<double, double, double> ShearDisplacement(
              double sigma_s, double K_s, double delta_peak, double JRC, double JCS,
              double sigma_eff, double sigma_EFF, double phi_r, const std::string& method) const;


    /**
     * @brief Calculates the shear dilation (delta_d) and mobilized dilation angle.
     *
     * Implements logic from FFSA_ShearDilation.m.
     *
     * @param delta_s Shear displacement [mm].
     * @param delta_peak Peak shear displacement [mm].
     * @param JRC Joint roughness coefficient [-].
     * @param JCS Joint wall compressive strength [MPa].
     * @param sigma_eff Effective normal stress (for dilation) [MPa].
     * @param phi_r Residual friction angle [°].
     * @param M Damage coefficient [-].
     * @param method Method how to calculate shear dilation ('integrate', 'integrate_pos', 'last').
     * @return std::tuple<double, double, double> A tuple containing:
     * - delta_d: Shear dilation [mm].
     * - JRC_mob: Mobilized JRC [-].
     * - phi_d_mob: Mobilized dilation angle [°].
     */
    std::tuple<double, double, double> ShearDilation(
              double delta_s, double delta_peak, double JRC, double JCS, double sigma_eff,
              double phi_r, double M, const std::string& method) const;
};


/// FFSA calculation demonstrated on two synthetic datasets
int demoFFSA();

} // csmp

#endif // CSMP_FAR_FIELD_STRESS_APERTURE_APPROXIMATION_H
