/*
 * C++ adapter for the Rust sample-rate converter.
 *
 * The vector-based interface stays unchanged for the JNI analyzer. Rust owns
 * the DSP implementation; this file only bridges std::vector to a stable C ABI.
 */

#include "resampler.h"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

extern "C" {
std::size_t bitchord_resampler_output_len(
    std::size_t input_len, double input_rate, double output_rate);

std::size_t bitchord_resampler_process(
    const float* input, std::size_t input_len,
    double input_rate, double output_rate,
    float* output, std::size_t output_capacity);
}

namespace bitchord::smart {

std::vector<float> Resample(
    const std::vector<float>& input,
    double input_rate,
    double output_rate
) {
  if (input.empty() ||
      input.size() > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
    return {};
  }

  const std::size_t output_size =
      bitchord_resampler_output_len(input.size(), input_rate, output_rate);
  if (output_size == 0 ||
      output_size > std::vector<float>().max_size() ||
      output_size > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
    return {};
  }

  std::vector<float> output(output_size);
  const std::size_t written = bitchord_resampler_process(
      input.data(), input.size(), input_rate, output_rate, output.data(), output.size());

  if (written != output_size) {
    return {};
  }
  return output;
}

}  // namespace bitchord::smart
