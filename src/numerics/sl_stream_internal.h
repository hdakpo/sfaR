////////////////////////////////////////////////////////////////////////////////
//
// Shared accumulation for streaming simulated likelihoods
//
////////////////////////////////////////////////////////////////////////////////

// Accumulator contract ----------
// Accumulate log-sum-exp likelihood terms and weighted score/moment statistics
// without storing a matrix of observation-by-simulation draws.
// The caller supplies the log integrand and statistics for each retained draw.
// Distribution-specific files choose their prior transform or importance
// proposal.
// A weighted statistic mean is formed with the same denominator as its
// simulated
// likelihood contribution.
// Normalization by the requested draw count and observation weights belongs to
// the caller, not to the statistical distribution definition.

#ifndef SFAR_SL_STREAM_INTERNAL_H
#define SFAR_SL_STREAM_INTERNAL_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace sfar_sl {

// ================================================================
// Online stable log-sum-exp accumulator
// Maintains
//     sum_r exp(a_r)
// and K quantities
//     sum_r exp(a_r) * z_{rk}
// without storing draws.
// ================================================================

class LogWeightedAccumulator {

private:
  bool initialized_;

  double max_log_;

  double weight_sum_;

  std::vector<double> weighted_sums_;

public:
  explicit LogWeightedAccumulator(int n_statistics = 0)
      : initialized_(false), max_log_(-std::numeric_limits<double>::infinity()),
        weight_sum_(0.0), weighted_sums_(n_statistics, 0.0) {}

  inline void reset() {

    initialized_ = false;

    max_log_ = -std::numeric_limits<double>::infinity();

    weight_sum_ = 0.0;

    std::fill(weighted_sums_.begin(), weighted_sums_.end(), 0.0);
  }

  inline void add(double log_weight, const std::vector<double> &statistics) {

    if (statistics.size() != weighted_sums_.size()) {

      throw std::invalid_argument("Incorrect number of streaming statistics.");
    }

    if (!initialized_) {

      initialized_ = true;

      max_log_ = log_weight;

      weight_sum_ = 1.0;

      for (std::size_t k = 0; k < statistics.size(); ++k) {

        weighted_sums_[k] = statistics[k];
      }

      return;
    }

    if (log_weight > max_log_) {

      const double rescale = std::exp(max_log_ - log_weight);

      weight_sum_ = weight_sum_ * rescale + 1.0;

      for (std::size_t k = 0; k < weighted_sums_.size(); ++k) {

        weighted_sums_[k] = weighted_sums_[k] * rescale + statistics[k];
      }

      max_log_ = log_weight;

      return;
    }

    const double weight = std::exp(log_weight - max_log_);

    weight_sum_ += weight;

    for (std::size_t k = 0; k < weighted_sums_.size(); ++k) {

      weighted_sums_[k] += weight * statistics[k];
    }
  }

  inline bool valid() const {

    return initialized_ && std::isfinite(max_log_) &&
           std::isfinite(weight_sum_) && weight_sum_ > 0.0;
  }

  inline double log_sum() const { return max_log_ + std::log(weight_sum_); }

  inline double log_mean(int n_draws) const {

    return log_sum() - std::log(static_cast<double>(n_draws));
  }

  inline double mean(int index) const {

    return weighted_sums_.at(index) / weight_sum_;
  }

  inline double weight_sum() const { return weight_sum_; }

  inline double max_log() const { return max_log_; }
};

} // namespace sfar_sl

#endif
