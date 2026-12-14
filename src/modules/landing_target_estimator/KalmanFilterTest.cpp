/****************************************************************************
 *
 *   Copyright (c) 2026 PX4 Development Team. All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 *
 * 1. Redistributions of source code must retain the above copyright
 *    notice, this list of conditions and the following disclaimer.
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in
 *    the documentation and/or other materials provided with the
 *    distribution.
 * 3. Neither the name PX4 nor the names of its contributors may be
 *    used to endorse or promote products derived from this software
 *    without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 * "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 * LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
 * FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
 * COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
 * INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
 * BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS
 * OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED
 * AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 * LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
 * ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 *
 ****************************************************************************/

/**
 * @file KalmanFilterTest.cpp
 * The landing target filter against the estimates of the filter before it
 * was typed.
 */

#include <gtest/gtest.h>

#include "KalmanFilter.h"

using landing_target_estimator::KalmanFilter;
using mp_units::si::metre;
using mp_units::si::second;

namespace
{

struct Checkpoint {
	int step;
	int accepted;
	float position; // [m]
	float velocity; // [m/s]
	float position_variance; // [m²]
	float velocity_variance; // [m²/s²]
	float innovation; // [m]
	float innovation_variance; // [m²]
};

// The original filter's estimates over the sequence below, before it was
// typed (upstream KalmanFilter.cpp, GCC 15 and Clang 22 alike).
const Checkpoint golden[] {
	{99, 20, 2.1915319f, -0.400624663f, 0.00743821589f, 0.00914820842f, -0.102613449f, 0.0491373539f},
	{254, 50, 0.984120071f, -0.398305655f, 0.00645649806f, 0.00696109096f, 3.93387961f, 0.0464564972f},
	{499, 99, -0.985852301f, -0.409067392f, 0.0055560125f, 0.0064436188f, -0.0652047396f, 0.046452228f},
};

// The typed filter may round apart from the original: bounded relatively.
constexpr float tolerance = 1e-5f;

void expect_near(float actual, float expected)
{
	EXPECT_NEAR(actual, expected, tolerance * fabsf(expected));
}

} // namespace

// A 50 Hz prediction from the vehicle's acceleration, a position measured
// every 5 predictions, one of them an outlier: the estimates match the
// original filter's, and the outlier is rejected.
TEST(LandingTargetKalmanFilter, MatchesTheOriginalFilter)
{
	using Acceleration = KalmanFilter::Acceleration;
	using AccelerationVariance = KalmanFilter::AccelerationVariance;
	KalmanFilter kf;
	kf.init(3.f * metre, -0.4f * metre / second, 0.5f * metre * metre, 0.1f * (metre / second) * (metre / second));
	int accepted = 0;
	size_t checked = 0;

	for (int k = 0; k < 500; ++k) {
		const float acc = 0.2f * static_cast<float>((k % 9) - 4);
		kf.predict(0.02f * second, acc * Acceleration::reference, 0.25f * AccelerationVariance::reference);

		if (k % 5 == 4) {
			float z = 3.f - 0.008f * static_cast<float>(k) + 0.05f * static_cast<float>((k % 7) - 3);

			if (k == 254) {
				z += 4.f; // an outlier, rejected
			}

			accepted += kf.update(z * metre, 0.04f * metre * metre) ? 1 : 0;
		}

		if (checked < sizeof(golden) / sizeof(golden[0]) && k == golden[checked].step) {
			const Checkpoint &expected = golden[checked];
			EXPECT_EQ(accepted, expected.accepted);
			expect_near(kf.position().numerical_value_in(metre), expected.position);
			expect_near(kf.velocity().numerical_value_in(metre / second), expected.velocity);
			expect_near(kf.position_variance().numerical_value_in(metre * metre), expected.position_variance);
			expect_near(kf.velocity_variance().numerical_value_in((metre / second) * (metre / second)),
				    expected.velocity_variance);
			expect_near(kf.innovation().numerical_value_in(metre), expected.innovation);
			expect_near(kf.innovation_variance().numerical_value_in(metre * metre), expected.innovation_variance);
			checked++;
		}
	}

	EXPECT_EQ(checked, sizeof(golden) / sizeof(golden[0]));
}
