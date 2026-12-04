////////////////////////////////////////////////////////////////////////////////
//
// Reproducible streaming uniform and QMC draws
//
////////////////////////////////////////////////////////////////////////////////

// Draw contract ----------
// DrawStream maps observation/draw indices and fixed simulation controls to
// uniform inputs used by the distribution-specific transforms.
// It supports random, antithetic, MLHS, Halton, generalized Halton, Sobol and
// shifted Sobol streams, with uniform accepted as an alias for random.
// Inputs are clipped to the open unit interval before inverse-CDF transforms.
// A fixed stream holds the driving draws constant as model parameters vary.
// The gamma, normal or Beta transformation is the caller's responsibility.

#ifndef SFAR_QMC_INTERNAL_H
#define SFAR_QMC_INTERNAL_H

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace sfar_qmc {

// ================================================================
// Basic helpers
// ================================================================

inline double clip01(double u) {

  const double eps = std::numeric_limits<double>::epsilon();

  if (u <= eps) {
    return eps;
  }

  if (u >= 1.0 - eps) {
    return 1.0 - eps;
  }

  return u;
}

inline bool is_power_of_two(int n) { return n > 0 && (n & (n - 1)) == 0; }

inline bool is_prime(int n) {

  if (n < 2) {
    return false;
  }

  if (n == 2) {
    return true;
  }

  if (n % 2 == 0) {
    return false;
  }

  for (int d = 3; static_cast<long long>(d) * d <= n; d += 2) {

    if (n % d == 0) {
      return false;
    }
  }

  return true;
}

// ================================================================
// SplitMix64
// Counter-based deterministic pseudo-random generator.
// ================================================================

inline std::uint64_t splitmix64(std::uint64_t x) {

  x += 0x9E3779B97F4A7C15ULL;

  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;

  x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;

  return x ^ (x >> 31);
}

inline double counter_uniform(std::uint64_t seed, std::uint64_t observation,
                              std::uint64_t draw, std::uint64_t stream = 0ULL) {

  const std::uint64_t key = seed ^
                            (0xD2B74407B1CE6E93ULL * (observation + 1ULL)) ^
                            (0xCA5A826395121157ULL * (draw + 1ULL)) ^
                            (0x9E3779B97F4A7C15ULL * (stream + 1ULL));

  const std::uint64_t z = splitmix64(key);

  const double numerator = static_cast<double>(z >> 11) + 0.5;

  return numerator / 9007199254740992.0;
}

// ================================================================
// Halton
// ================================================================

inline double radical_inverse(std::uint64_t index, int base) {

  double factor = 1.0 / static_cast<double>(base);

  double value = 0.0;

  const std::uint64_t b = static_cast<std::uint64_t>(base);

  while (index > 0ULL) {

    const int digit = static_cast<int>(index % b);

    value += factor * static_cast<double>(digit);

    index /= b;

    factor /= static_cast<double>(base);
  }

  return value;
}

inline int digits_needed(std::uint64_t max_index, int base) {

  int n = 1;

  const std::uint64_t b = static_cast<std::uint64_t>(base);

  while (max_index >= b) {

    max_index /= b;

    ++n;
  }

  return n;
}

inline double radical_inverse_linear_shifted(std::uint64_t index, int base,
                                             int multiplier,
                                             const std::vector<int> &shifts) {

  double factor = 1.0 / static_cast<double>(base);

  double value = 0.0;

  const std::uint64_t b = static_cast<std::uint64_t>(base);

  for (int k = 0; k < static_cast<int>(shifts.size()); ++k) {

    int digit = 0;

    if (index > 0ULL) {

      digit = static_cast<int>(index % b);

      index /= b;
    }

    const int transformed_digit = (multiplier * digit + shifts[k]) % base;

    value += factor * static_cast<double>(transformed_digit);

    factor /= static_cast<double>(base);
  }

  return value;
}

// ================================================================
// Sobol 1D
// ================================================================

inline std::uint64_t reverse_bits64(std::uint64_t x) {

  x = ((x & 0x5555555555555555ULL) << 1) | ((x >> 1) & 0x5555555555555555ULL);

  x = ((x & 0x3333333333333333ULL) << 2) | ((x >> 2) & 0x3333333333333333ULL);

  x = ((x & 0x0F0F0F0F0F0F0F0FULL) << 4) | ((x >> 4) & 0x0F0F0F0F0F0F0F0FULL);

  x = ((x & 0x00FF00FF00FF00FFULL) << 8) | ((x >> 8) & 0x00FF00FF00FF00FFULL);

  x = ((x & 0x0000FFFF0000FFFFULL) << 16) | ((x >> 16) & 0x0000FFFF0000FFFFULL);

  return (x << 32) | (x >> 32);
}

inline double uint64_to_unit01(std::uint64_t x) {

  return static_cast<double>(x >> 11) / 9007199254740992.0;
}

inline double sobol_1d(std::uint64_t index) {

  const std::uint64_t gray = index ^ (index >> 1);

  return uint64_to_unit01(reverse_bits64(gray));
}

inline double sobol_1d_shifted(std::uint64_t index, std::uint64_t shift) {

  const std::uint64_t gray = index ^ (index >> 1);

  return uint64_to_unit01(reverse_bits64(gray) ^ shift);
}

// ================================================================
// Draw type
// ================================================================

enum class DrawType {
  Random,
  Antithetic,
  MLHS,
  Halton,
  GHalton,
  Sobol,
  SobolShift
};

inline DrawType parse_draw_type(std::string type) {

  if (type == "uniform") {
    type = "random";
  }

  if (type == "random") {
    return DrawType::Random;
  }

  if (type == "antithetic") {
    return DrawType::Antithetic;
  }

  if (type == "mlhs") {
    return DrawType::MLHS;
  }

  if (type == "halton") {
    return DrawType::Halton;
  }

  if (type == "ghalton") {
    return DrawType::GHalton;
  }

  if (type == "sobol") {
    return DrawType::Sobol;
  }

  if (type == "sobol_shift") {
    return DrawType::SobolShift;
  }

  throw std::invalid_argument("Unknown simulation draw type.");
}

// ================================================================
// Simulation settings
// ================================================================

struct SimulationConfig {

  int n_draws = 1000;

  DrawType type = DrawType::Halton;

  std::uint64_t seed = 12345ULL;

  int prime = 2;

  int burn = 100;

  int leap = 0;
};

// ================================================================
// Streaming draw generator
// ================================================================

class DrawStream {

private:
  SimulationConfig config_;

  int n_observations_;

  std::uint64_t first_index_;

  std::uint64_t step_;

  std::uint64_t sobol_shift_;

  int ghalton_multiplier_;

  std::vector<int> ghalton_shifts_;

public:
  DrawStream(int n_observations, const SimulationConfig &config)
      : config_(config), n_observations_(n_observations),
        first_index_(static_cast<std::uint64_t>(config.burn) + 1ULL),
        step_(static_cast<std::uint64_t>(config.leap) + 1ULL),
        sobol_shift_(0ULL), ghalton_multiplier_(1) {

    if (n_observations_ < 1) {
      throw std::invalid_argument("Number of observations must be positive.");
    }

    if (config_.n_draws < 1) {
      throw std::invalid_argument(
          "Number of simulation draws must be positive.");
    }

    if (config_.burn < 0) {
      throw std::invalid_argument("'burn' must be nonnegative.");
    }

    if (config_.leap < 0) {
      throw std::invalid_argument("'leap' must be nonnegative.");
    }

    if (config_.type == DrawType::Antithetic && config_.n_draws % 2 != 0) {

      throw std::invalid_argument(
          "Antithetic simulation requires an even number of draws.");
    }

    if ((config_.type == DrawType::Halton ||
         config_.type == DrawType::GHalton) &&
        !is_prime(config_.prime)) {

      throw std::invalid_argument("Halton base must be prime.");
    }

    // ----------------------------------------------------------
    if ((config_.type == DrawType::Halton ||
         config_.type == DrawType::GHalton) &&
        (static_cast<long long>(config_.leap) + 1) % config_.prime == 0)
      throw std::invalid_argument(
          "Halton leap+1 must be coprime to its prime base.");

    // Fixed Sobol shift
    // ----------------------------------------------------------

    sobol_shift_ = splitmix64(config_.seed ^ 0xA0761D6478BD642FULL);

    // ----------------------------------------------------------
    // Fixed generalized-Halton randomization
    // ----------------------------------------------------------

    if (config_.type == DrawType::GHalton) {

      if (config_.prime > 2) {

        const std::uint64_t z =
            splitmix64(config_.seed ^ 0xE7037ED1A0B428DBULL);

        ghalton_multiplier_ =
            1 +
            static_cast<int>(z % static_cast<std::uint64_t>(config_.prime - 1));
      }

      const std::uint64_t total_draws =
          static_cast<std::uint64_t>(n_observations_) *
          static_cast<std::uint64_t>(config_.n_draws);

      const std::uint64_t last_index =
          first_index_ + (total_draws - 1ULL) * step_;

      const int n_digits = digits_needed(last_index, config_.prime);

      ghalton_shifts_.resize(n_digits);

      for (int k = 0; k < n_digits; ++k) {

        const std::uint64_t z =
            splitmix64(config_.seed ^ (0x8EBC6AF09C88C6E3ULL *
                                       static_cast<std::uint64_t>(k + 1)));

        ghalton_shifts_[k] =
            static_cast<int>(z % static_cast<std::uint64_t>(config_.prime));
      }
    }
  }

  inline int n_draws() const { return config_.n_draws; }

  inline double operator()(int observation, int draw) const {

    // ----------------------------------------------------------
    // Random
    // ----------------------------------------------------------

    if (config_.type == DrawType::Random) {

      return clip01(counter_uniform(config_.seed, observation, draw));
    }

    // ----------------------------------------------------------
    // Antithetic
    // ----------------------------------------------------------

    if (config_.type == DrawType::Antithetic) {

      const int half = config_.n_draws / 2;

      if (draw < half) {

        return clip01(counter_uniform(config_.seed, observation, draw));
      }

      return clip01(1.0 -
                    counter_uniform(config_.seed, observation, draw - half));
    }

    // ----------------------------------------------------------
    // MLHS
    // No shuffle is needed for a simulation SUM.
    // ----------------------------------------------------------

    if (config_.type == DrawType::MLHS) {

      const double shift =
          counter_uniform(config_.seed, observation, 0ULL, 12345ULL);

      return clip01((static_cast<double>(draw) + shift) /
                    static_cast<double>(config_.n_draws));
    }

    // ----------------------------------------------------------
    // Global row-major QMC index
    // ----------------------------------------------------------

    const std::uint64_t k = static_cast<std::uint64_t>(observation) *
                                static_cast<std::uint64_t>(config_.n_draws) +
                            static_cast<std::uint64_t>(draw);

    const std::uint64_t index = first_index_ + k * step_;

    // ----------------------------------------------------------
    // Halton
    // ----------------------------------------------------------

    if (config_.type == DrawType::Halton) {

      return clip01(radical_inverse(index, config_.prime));
    }

    // ----------------------------------------------------------
    // Generalized Halton
    // ----------------------------------------------------------

    if (config_.type == DrawType::GHalton) {

      return clip01(radical_inverse_linear_shifted(
          index, config_.prime, ghalton_multiplier_, ghalton_shifts_));
    }

    // ----------------------------------------------------------
    // Sobol
    // ----------------------------------------------------------

    if (config_.type == DrawType::Sobol) {

      return clip01(sobol_1d(index));
    }

    // ----------------------------------------------------------
    // Sobol with fixed digital shift
    // ----------------------------------------------------------

    return clip01(sobol_1d_shifted(index, sobol_shift_));
  }
};

} // namespace sfar_qmc

#endif
