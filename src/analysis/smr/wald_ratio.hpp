#pragma once

#include <cmath>

#include "infra/distributions.hpp"

namespace smr {

struct SmrEstimate {
    double effect_;
    double standard_error_;
    double p_value_;
};

inline SmrEstimate compute_smr_estimate(double gwas_effect, double gwas_se, double eqtl_effect, double eqtl_se,
                                        double sample_correlation, bool sample_overlap) {
    SmrEstimate estimate;
    estimate.effect_ = gwas_effect / eqtl_effect;
    estimate.standard_error_ = -9;
    if (sample_overlap) {
        estimate.standard_error_ = std::sqrt(
            gwas_se * gwas_se / (eqtl_effect * eqtl_effect) +
            eqtl_se * eqtl_se * gwas_effect * gwas_effect /
                (eqtl_effect * eqtl_effect * eqtl_effect * eqtl_effect) -
            2 * sample_correlation * gwas_se * eqtl_se * gwas_effect /
                (eqtl_effect * eqtl_effect * eqtl_effect));
    } else {
        estimate.standard_error_ =
            std::sqrt((gwas_se * gwas_se * eqtl_effect * eqtl_effect + eqtl_se * eqtl_se * gwas_effect * gwas_effect) /
                      (eqtl_effect * eqtl_effect * eqtl_effect * eqtl_effect));
    }
    double chi_square = estimate.effect_ * estimate.effect_ /
                        (estimate.standard_error_ * estimate.standard_error_);
    estimate.p_value_ = distributions::pchisq(chi_square, 1);
    return estimate;
}

}  // namespace smr
