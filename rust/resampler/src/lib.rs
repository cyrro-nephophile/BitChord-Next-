/*
 * Ported to Rust from BitChord's Orchard-derived resampler.
 *
 * Copyright (C) 2026 SFG545 (original Orchard implementation)
 * Copyright (C) 2026 Kushagra Singh (BitChord adaptation)
 *
 * Orchard's original source is licensed under the GNU Affero General Public
 * License, version 3 or later. Per AGPLv3 section 13, this file is combined
 * here into BitChord -- a work licensed under the GNU General Public
 * License, version 3 or later -- and remains itself governed by the AGPLv3
 * as part of that combination.
 *
 * This program is free software: you can redistribute it and/or modify it
 * under the terms of the GNU Affero General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or (at
 * your option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU Affero
 * General Public License for more details.
 *
 * You should have received a copy of the GNU Affero General Public License
 * along with this program. If not, see <https://www.gnu.org/licenses/>.
 */

use std::panic::{catch_unwind, AssertUnwindSafe};
use std::slice;

const PI: f64 = std::f64::consts::PI;
const ZERO_CROSSINGS: usize = 32;
const KERNEL_RESOLUTION: f64 = 512.0;
const MAX_PHASES: usize = 1024;
const MAX_OUTPUT_SAMPLES: usize = i32::MAX as usize;
const MAX_KERNEL_TABLE_ENTRIES: usize = 16 * 1024 * 1024;
const MAX_POLYPHASE_WEIGHTS: usize = 64 * 1024 * 1024;

fn valid_rates(input_rate: f64, output_rate: f64) -> bool {
    input_rate.is_finite() && output_rate.is_finite() && input_rate > 0.0 && output_rate > 0.0
}

fn output_len(input_len: usize, input_rate: f64, output_rate: f64) -> Option<usize> {
    if input_len == 0 || !valid_rates(input_rate, output_rate) {
        return Some(0);
    }
    if (input_rate - output_rate).abs() < 1.0e-6 {
        return (input_len <= MAX_OUTPUT_SAMPLES).then_some(input_len);
    }
    let count = (input_len as f64 * (output_rate / input_rate)).floor();
    if !count.is_finite() || count < 0.0 || count > MAX_OUTPUT_SAMPLES as f64 {
        return None;
    }
    Some(count as usize)
}

#[inline]
fn sinc(value: f64) -> f64 {
    if value.abs() < 1.0e-12 {
        1.0
    } else {
        let scaled = PI * value;
        scaled.sin() / scaled
    }
}

#[inline]
fn blackman(position: f64) -> f64 {
    0.42 - 0.5 * (2.0 * PI * position).cos() + 0.08 * (4.0 * PI * position).cos()
}

#[inline]
fn kernel_at(offset: f64, cutoff: f64, half_width: f64) -> f64 {
    let offset = offset.abs();
    if offset >= half_width {
        return 0.0;
    }
    let window = blackman((offset + half_width) / (2.0 * half_width));
    2.0 * cutoff * sinc(2.0 * cutoff * offset) * window
}

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let next = a % b;
        a = b;
        b = next;
    }
    a
}

fn whole_rate(rate: f64) -> Option<u64> {
    let rounded = rate.round();
    if rounded < 1.0 || (rate - rounded).abs() > 1.0e-9 || rounded >= i64::MAX as f64 {
        None
    } else {
        Some(rounded as u64)
    }
}

// Integer-rate fast path: precompute one normalized FIR row per fractional phase.
fn resample_polyphase(input: &[f32], input_rate: u64, output_rate: u64) -> Option<Vec<f32>> {
    let divisor = gcd(input_rate, output_rate);
    let up = output_rate / divisor;
    let down = input_rate / divisor;
    if up > MAX_PHASES as u64 {
        return None;
    }

    let ratio = up as f64 / down as f64;
    let cutoff = 0.5 * ratio.min(1.0);
    let half_width = ZERO_CROSSINGS as f64 / (2.0 * cutoff);
    let count = (input.len() as f64 * ratio).floor() as usize;
    if count == 0 || count > MAX_OUTPUT_SAMPLES {
        return Some(Vec::new());
    }

    let reach_f = half_width.ceil() + 1.0;
    if !reach_f.is_finite() || reach_f > (i64::MAX / 4) as f64 {
        return Some(Vec::new());
    }
    let reach = reach_f as i64;
    let taps_i64 = 2 * reach + 1;
    let taps = usize::try_from(taps_i64).ok()?;
    let phases = usize::try_from(up).ok()?;
    let weight_count = phases.checked_mul(taps)?;
    if weight_count > MAX_POLYPHASE_WEIGHTS {
        return Some(Vec::new());
    }

    let mut weights = vec![0.0_f32; weight_count];
    let mut row = vec![0.0_f64; taps];
    for phase in 0..phases {
        let fraction = phase as f64 / phases as f64;
        let mut sum = 0.0_f64;
        for (tap, weight) in row.iter_mut().enumerate() {
            *weight = kernel_at(fraction - (tap as i64 - reach) as f64, cutoff, half_width);
            sum += *weight;
        }
        let destination = &mut weights[phase * taps..(phase + 1) * taps];
        for (target, source) in destination.iter_mut().zip(row.iter()) {
            *target = if sum != 0.0 { (*source / sum) as f32 } else { 0.0 };
        }
    }

    let input_len = i64::try_from(input.len()).ok()?;
    let mut output = vec![0.0_f32; count];
    for (index, sample) in output.iter_mut().enumerate() {
        let position = (index as i64).checked_mul(down as i64)?;
        let whole = position / up as i64;
        let phase = (position % up as i64) as usize;
        let row = &weights[phase * taps..(phase + 1) * taps];
        let first = whole - reach;

        if first >= 0 && first + taps_i64 <= input_len {
            let run = &input[first as usize..first as usize + taps];
            let mut sum = 0.0_f32;
            for (&weight, &value) in row.iter().zip(run.iter()) {
                sum += weight * value;
            }
            *sample = sum;
        } else {
            let mut sum = 0.0_f64;
            let mut weight_sum = 0.0_f64;
            for (tap_index, &weight) in row.iter().enumerate() {
                let tap = (first + tap_index as i64).clamp(0, input_len - 1) as usize;
                sum += weight as f64 * input[tap] as f64;
                weight_sum += weight as f64;
            }
            *sample = if weight_sum != 0.0 { (sum / weight_sum) as f32 } else { 0.0 };
        }
    }
    Some(output)
}

// Non-integral-rate fallback with a precomputed windowed-sinc kernel.
fn resample_general(input: &[f32], input_rate: f64, output_rate: f64) -> Vec<f32> {
    let ratio = output_rate / input_rate;
    let cutoff = 0.5 * ratio.min(1.0);
    let half_width = ZERO_CROSSINGS as f64 / (2.0 * cutoff);
    let count = match output_len(input.len(), input_rate, output_rate) {
        Some(value) => value,
        None => return Vec::new(),
    };
    if count == 0 {
        return Vec::new();
    }

    let table_size_f = (half_width * KERNEL_RESOLUTION).ceil() + 2.0;
    if !table_size_f.is_finite()
        || table_size_f > MAX_KERNEL_TABLE_ENTRIES as f64
        || half_width > (i64::MAX / 4) as f64
    {
        return Vec::new();
    }
    let table_size = table_size_f as usize;
    let mut kernel = vec![0.0_f64; table_size];
    for (index, value) in kernel.iter_mut().enumerate() {
        let offset = index as f64 / KERNEL_RESOLUTION;
        let window = blackman((offset + half_width) / (2.0 * half_width));
        *value = 2.0 * cutoff * sinc(2.0 * cutoff * offset) * window;
    }

    let last = input.len() as i64 - 1;
    let mut output = vec![0.0_f32; count];
    for (index, sample) in output.iter_mut().enumerate() {
        let centre = index as f64 / ratio;
        let first_f = (centre - half_width).ceil();
        let last_f = (centre + half_width).floor();
        if !first_f.is_finite()
            || !last_f.is_finite()
            || first_f < i64::MIN as f64
            || last_f > i64::MAX as f64
        {
            return Vec::new();
        }

        let first_tap = first_f as i64;
        let last_tap = last_f as i64;
        let mut sum = 0.0_f64;
        let mut weight_sum = 0.0_f64;
        for tap in first_tap..=last_tap {
            let offset = (centre - tap as f64).abs();
            let scaled = offset * KERNEL_RESOLUTION;
            let slot = scaled as usize;
            if slot + 1 >= table_size {
                continue;
            }
            let fraction = scaled - slot as f64;
            let weight = kernel[slot] + fraction * (kernel[slot + 1] - kernel[slot]);
            let clamped = tap.clamp(0, last) as usize;
            sum += weight * input[clamped] as f64;
            weight_sum += weight;
        }
        *sample = if weight_sum != 0.0 { (sum / weight_sum) as f32 } else { 0.0 };
    }
    output
}

fn resample(input: &[f32], input_rate: f64, output_rate: f64) -> Vec<f32> {
    if input.is_empty() || !valid_rates(input_rate, output_rate) {
        return Vec::new();
    }
    if (input_rate - output_rate).abs() < 1.0e-6 {
        return input.to_vec();
    }
    if let (Some(in_rate), Some(out_rate)) = (whole_rate(input_rate), whole_rate(output_rate)) {
        if let Some(output) = resample_polyphase(input, in_rate, out_rate) {
            return output;
        }
    }
    resample_general(input, input_rate, output_rate)
}

// Stable C ABI. The C++ adapter owns input and output storage; no Rust Vec crosses FFI.
#[no_mangle]
pub extern "C" fn bitchord_resampler_output_len(
    input_len: usize,
    input_rate: f64,
    output_rate: f64,
) -> usize {
    output_len(input_len, input_rate, output_rate).unwrap_or(0)
}

#[no_mangle]
pub unsafe extern "C" fn bitchord_resampler_process(
    input: *const f32,
    input_len: usize,
    input_rate: f64,
    output_rate: f64,
    output: *mut f32,
    output_capacity: usize,
) -> usize {
    let needed = match output_len(input_len, input_rate, output_rate) {
        Some(value) if value > 0 && value <= output_capacity => value,
        _ => return 0,
    };
    if input.is_null() || output.is_null() || input_len > isize::MAX as usize {
        return 0;
    }

    catch_unwind(AssertUnwindSafe(|| {
        let input_slice = unsafe { slice::from_raw_parts(input, input_len) };
        let result = resample(input_slice, input_rate, output_rate);
        if result.len() != needed {
            return 0;
        }
        unsafe { std::ptr::copy_nonoverlapping(result.as_ptr(), output, result.len()) };
        result.len()
    }))
    .unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sine(sample_rate: f64, frequency: f64, count: usize) -> Vec<f32> {
        (0..count)
            .map(|index| (2.0 * PI * frequency * index as f64 / sample_rate).sin() as f32)
            .collect()
    }

    fn rms(samples: &[f32]) -> f64 {
        let sum = samples.iter().map(|v| (*v as f64).powi(2)).sum::<f64>();
        (sum / samples.len().max(1) as f64).sqrt()
    }

    #[test]
    fn equal_rates_return_original_samples() {
        let input = vec![0.25, -0.5, 0.75, 0.0];
        assert_eq!(resample(&input, 48_000.0, 48_000.0), input);
    }

    #[test]
    fn invalid_inputs_return_empty_output() {
        assert!(resample(&[], 48_000.0, 11_025.0).is_empty());
        assert!(resample(&[1.0], 0.0, 11_025.0).is_empty());
        assert!(resample(&[1.0], f64::NAN, 11_025.0).is_empty());
        assert!(resample(&[1.0], 48_000.0, f64::INFINITY).is_empty());
    }

    #[test]
    fn output_length_matches_expected_ratio() {
        let input = vec![0.0; 48_000];
        assert_eq!(resample(&input, 48_000.0, 11_025.0).len(), 11_025);
    }

    #[test]
    fn dc_level_is_preserved() {
        let output = resample(&vec![0.375_f32; 48_000], 48_000.0, 11_025.0);
        assert!(!output.is_empty());
        assert!(output.iter().all(|v| (*v - 0.375).abs() < 1.0e-4));
    }

    #[test]
    fn passband_tone_survives_downsampling() {
        let output = resample(&sine(48_000.0, 440.0, 48_000), 48_000.0, 11_025.0);
        assert!(rms(&output[100..]) > 0.60);
    }

    #[test]
    fn frequencies_above_new_nyquist_are_rejected() {
        let output = resample(&sine(48_000.0, 20_000.0, 48_000), 48_000.0, 11_025.0);
        assert!(rms(&output[100..]) < 0.01);
    }

    #[test]
    fn non_integer_rates_use_general_fallback() {
        let output = resample(&sine(48_000.5, 440.0, 4_096), 48_000.5, 11_025.0);
        assert_eq!(output.len(), (4_096.0_f64 * 11_025.0 / 48_000.5).floor() as usize);
        assert!(output.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn c_abi_writes_into_caller_buffer() {
        let input = sine(48_000.0, 440.0, 4_800);
        let expected = bitchord_resampler_output_len(input.len(), 48_000.0, 11_025.0);
        let mut output = vec![0.0_f32; expected];
        let written = unsafe {
            bitchord_resampler_process(
                input.as_ptr(), input.len(), 48_000.0, 11_025.0, output.as_mut_ptr(), output.len(),
            )
        };
        assert_eq!(written, expected);
        assert!(output.iter().any(|v| v.abs() > 0.1));
    }
}
