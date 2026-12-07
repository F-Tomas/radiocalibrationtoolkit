"""Numerical regression checks extracted from the examples in docs/examples."""
import random

import healpy as hp
import numpy as np
import pandas as pd
import pytest
from scipy import constants

from radiocalibrationtoolkit import (
    create_rotation_parameters,
    rotate_default_hpmap_array_from_galactic2local_coordinates,
    integrate_hpmap,
    voltage_squared_spectral_density,
    integrate_spectral_density,
    robust_regression,
    get_fitted_voltage_calibration_params_and_noise_offsets,
    get_fitted_voltage_cal_params_and_noise_offsets_from_concat_sim_dfs,
    distort_array,
    Mock_trace_generator,
    time_trace_df_2_spectra_df,
    get_energy_from_time_trace,
    get_energy_from_one_sided_spectrum,
)


@pytest.fixture
def seeded():
    """Restore both global random states after each stochastic test."""
    numpy_state = np.random.get_state()
    python_state = random.getstate()
    np.random.seed(12345)
    random.seed(12345)
    yield
    np.random.set_state(numpy_state)
    random.setstate(python_state)


def test_rotation_parameters_and_sidereal_period():
    # permanent_hpmap_array_rotation.ipynb and the LFmap working example.
    np.testing.assert_allclose(create_rotation_parameters(18, -35.206667),
                               (90, 125.206667))
    assert create_rotation_parameters(0, -35.206667) == create_rotation_parameters(
        24, -35.206667
    )


def test_rotation_preserves_smooth_map_and_roundtrip():
    nside = 32
    theta, phi = hp.pix2ang(nside, np.arange(hp.nside2npix(nside)))
    sky = 100 + 20*np.sin(theta)*np.cos(phi) + 10*np.cos(theta)
    latitude = -35.206667
    sums = []
    for lst in (0, 6, 12, 18, 24):
        rotated = rotate_default_hpmap_array_from_galactic2local_coordinates(
            sky, lst, latitude, nside_transform=128
        )
        assert rotated.shape == sky.shape
        assert np.isfinite(rotated).all()
        sums.append(rotated.sum())
        restored = rotate_default_hpmap_array_from_galactic2local_coordinates(
            rotated, lst, latitude, inv=True, nside_transform=128
        )
        # Pixel resampling is not exactly reversible.
        np.testing.assert_allclose(restored, sky, atol=1.5, rtol=0)
    np.testing.assert_allclose(np.asarray(sums)/sky.sum(), 1, atol=0.002, rtol=0)


def test_isotropic_map_integral_and_voltage_scaling():
    # gaussian_error_propagation.ipynb: V^2 spectral density proportional
    # to the integral of T_sky times squared antenna response.
    sky = np.full(hp.nside2npix(16), 100.0)
    antenna = np.full_like(sky, 2.0)
    np.testing.assert_allclose(integrate_hpmap(sky), 400*np.pi, rtol=0.002)
    v45 = voltage_squared_spectral_density(antenna, sky, 45)
    expected = ((45e6)**2 * 2*constants.k/constants.c**2
                * constants.physical_constants["characteristic impedance of vacuum"][0]
                * 400*np.pi*4)
    np.testing.assert_allclose(v45, expected, rtol=0.002, atol=0)
    np.testing.assert_allclose(
        voltage_squared_spectral_density(antenna*2, sky*3, 90)/v45,
        48, rtol=1e-12
    )


@pytest.mark.parametrize("method", ["quad", "on_discontinuous_function"])
def test_integrate_constant_spectral_density(method):
    # mock_power_dataset.ipynb: MHz bands are integrated in Hz.
    frequencies = np.array([30., 31., 32., 33.])
    density = pd.DataFrame([[2e-12]*4, [3e-12]*4], columns=frequencies)
    integrated = integrate_spectral_density(
        density, frequencies, integrating_method=method
    )
    np.testing.assert_allclose(integrated.values,
                               np.array([[2e-6]*3, [3e-6]*3]), rtol=1e-10, atol=0)


def test_seeded_band_calibration_recovers_gain_and_noise(seeded):
    # calibration-example.ipynb: fit measured power = gain^2 * simulated + noise.
    lst = np.arange(24)
    frequencies = [40., 55., 70.]
    phase = 2*np.pi*lst/24
    simulated = pd.DataFrame(
        np.column_stack([10+5*np.cos(phase+shift) for shift in (0, .4, .8)]),
        index=lst, columns=frequencies
    )
    gain = np.array([0.85, 1.10, 1.35])
    noise = np.array([2., 3., 4.])
    measured = simulated*gain**2 + noise
    measured += np.random.normal(0, 0.015, measured.shape)
    measured.iloc[4, :] += 8  # outliers must not dominate the Huber fit

    slopes, intercepts = get_fitted_voltage_calibration_params_and_noise_offsets(
        simulated, measured
    )
    np.testing.assert_allclose(slopes.iloc[0], gain, rtol=0, atol=.005)
    np.testing.assert_allclose(intercepts.iloc[0], noise, rtol=0, atol=.12)
    for i, freq in enumerate(frequencies):
        intercept, slope = robust_regression(simulated[freq], measured[freq])
        np.testing.assert_allclose([intercept, slope],
                                   [intercepts.iloc[0, i], slopes.iloc[0, i]**2])

    concat = pd.concat([simulated, simulated*4], keys=["reference", "scaled"])
    s, n = get_fitted_voltage_cal_params_and_noise_offsets_from_concat_sim_dfs(
        concat, measured
    )
    np.testing.assert_allclose(s.loc["reference"], slopes.iloc[0], rtol=1e-10)
    np.testing.assert_allclose(s.loc["scaled"], slopes.iloc[0]/2, rtol=1e-10)
    np.testing.assert_allclose(n.loc["scaled"], intercepts.iloc[0], rtol=1e-10)


def test_distortion_fixed_seed_and_expected_variance(seeded):
    # gaussian_error_propagation.ipynb: Gaussian relative sky error.
    values = np.full(12000, 100.)
    first = distort_array(values, rstd=.3)
    np.random.seed(12345)
    np.testing.assert_array_equal(first, distort_array(values, rstd=.3))
    np.testing.assert_array_equal(distort_array(values, rstd=0), values)
    assert abs(first.mean()/100-1) < .01
    assert abs(first.std()/100-.3) < .01


def test_mock_trace_seed_and_parseval(seeded):
    # mock_power_dataset.ipynb: seeded time traces -> FFT -> energy.
    frequencies = [0., 125.]
    density = pd.DataFrame(np.full((2, 2), 1e-15),
                           index=[0., 24.], columns=frequencies)
    model = Mock_trace_generator(
        sidereal_voltage2_density_DF=density,
        hw_response_func=lambda f: np.ones_like(f),
        impedance_func=lambda f: np.full_like(f, 50.),
        time_trace_size=128, sampling_frequency_MHz=250,
    )
    first = model.generate_mock_trace(size=3, rounding=False)
    np.random.seed(12345)
    random.seed(12345)
    second = model.generate_mock_trace(size=3, rounding=False)
    pd.testing.assert_frame_equal(first, second)
    spectra = time_trace_df_2_spectra_df(first, DSC=2, sampling_frequency_MHz=250)
    np.testing.assert_allclose(spectra.columns, np.fft.rfftfreq(128, d=1/250))
    assert first.shape == (3, 130)
    assert spectra.shape == (3, 65)
    for trace, spectrum in zip(first.iloc[:, 2:].values, spectra.values):
        np.testing.assert_allclose(
            get_energy_from_one_sided_spectrum(spectrum),
            get_energy_from_time_trace(trace), rtol=1e-12, atol=0
        )
