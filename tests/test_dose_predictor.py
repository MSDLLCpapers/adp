import unittest
from copy import deepcopy
from unittest.mock import patch
import math

import numpy as np

from adp.DosePredictor import DosePredictor


class DosePredictorTest(unittest.TestCase):
    def setUp(self) -> None:
        self.example_dose_predictor = DosePredictor(
            animal='RAT',
            pk_model='two_comp',
            parent_weight=392.478,
            bioavailability=0.75,
            absorption_rate_constant=3,
            human_fraction_unbound=10,
            animal_fraction_unbound=30,
            target_concentration=10,
            in_vitro_potency_uM=10,
            pk_target='Ctrough',
            tau=24,
            time_t=1,
            is_single_dose=False,
            animal_v1_L_per_kg=0.23,
            animal_v2_L_per_kg=0.88,
            animal_cl_L_per_hr_per_kg=0.24,
            animal_cl2_L_per_hr_per_kg=0.24
        )

    def test_add_comment_with_repeated_comment_should_not_add_comment(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.execution_comments = []

        # Act
        dose_predictor.add_comment('test comment')
        self.assertEqual(1, len(dose_predictor.execution_comments))

        dose_predictor.add_comment('test comment')
        self.assertEqual(1, len(dose_predictor.execution_comments))

        dose_predictor.add_comment('other comment')
        self.assertEqual(2, len(dose_predictor.execution_comments))

    # TODO: ADD this test when EV is implemented
    # def test_calculate_ev_adp_result_by_animal_two_comp_should_return_adp_result(self):
    #     human_pk_predictor = deepcopy(self.example_human_pk_predictor)
    #     ev_study = deepcopy(self.example_study)
    #     ev_study.is_iv = False
    #     ev_study.results = [deepcopy(self.ev_cpk_result)]
    #     human_pk_predictor._studies = [ev_study]
    #     human_pk_predictor._is_iv = human_pk_predictor.is_iv()
    #     adp_result = human_pk_predictor.calculate_adp_result_by_adp_study(comp_model="two_comp")
    #
    #     self.assertEqual(0.75, round(adp_result.f, 2))
    #     self.assertEqual(0.004, round(adp_result.ka, 3))
    #     self.assertEqual(0.20, round(adp_result.hcl, 2))
    #     self.assertEqual(0.08, round(adp_result.hV1, 2))
    #     self.assertEqual(0.29, round(adp_result.hV2, 2))
    #     self.assertEqual(0.33, round(adp_result.hQ, 2))
    #     self.assertEqual(107.40, round(adp_result.target_dose, 2))
    #     self.assertEqual(5.93, round(adp_result.t_max, 2))
    #     self.assertEqual(10.14, round(adp_result.c_max, 2))
    #     self.assertEqual(30.43, round(adp_result.mrt, 2))
    #     self.assertEqual(21.09, round(adp_result.half_life, 2))
    #     self.assertEqual(241.10, round(adp_result.auc_tau, 2))
    #     self.assertIsNone(adp_result.auc_inf)
    #     self.assertEqual(6.43, round(adp_result.vle, 2))
    #     self.assertEqual(10, round(adp_result.pgp, 2))
    #     self.assertEqual(30, round(adp_result.fup_animal, 2))
    #     self.assertEqual(10, round(adp_result.fup_human, 2))

    def test_predict_two_comp_dose_with_animal_values_should_predict_adp_parameters(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)

        # Act
        dose_predictor.predict()

        # Assert
        self.assertEqual(0.75, round(dose_predictor.bioavailability, 2))
        self.assertEqual(3, round(dose_predictor.absorption_rate_constant, 2))
        self.assertEqual(0.20, round(dose_predictor.human_cl_L_per_hr_per_kg * 1000 / 60, 2))
        self.assertEqual(0.08, round(dose_predictor.human_v1_L_per_kg, 2))
        self.assertEqual(0.29, round(dose_predictor.human_v2_L_per_kg, 2))
        self.assertEqual(0.33, round(dose_predictor.human_cl2_L_per_hr_per_kg * 1000 / 60, 2))
        self.assertEqual(33.20, round(dose_predictor.target_dose_mg, 2))
        self.assertEqual(0.77, round(dose_predictor.time_to_max_concentration, 2))
        self.assertEqual(10.22, round(dose_predictor.max_concentration, 2))
        self.assertEqual(30.43, round(dose_predictor.mean_residence_time, 2))
        self.assertEqual(21.09, round(dose_predictor.half_life, 2))
        self.assertEqual(74.53, round(dose_predictor.auc_tau, 2))
        self.assertTrue(np.isnan(dose_predictor.auc_infinity))
        self.assertEqual(6.43, round(dose_predictor.volume_ligand_efficiency, 2))
        self.assertEqual(30, round(dose_predictor.animal_fraction_unbound, 2))
        self.assertEqual(10, round(dose_predictor.human_fraction_unbound, 2))

    def test_predict_two_comp_dose_with_human_values_should_predict_adp_parameters(self):
        # Arrange
        dose_predictor = DosePredictor(
            animal='RAT',
            pk_model='two_comp',
            parent_weight=10,
            bioavailability=0.75,
            absorption_rate_constant=3,
            human_fraction_unbound=50,
            animal_fraction_unbound=30,
            target_concentration=10,
            in_vitro_potency_uM=10,
            pk_target='Ctrough',
            tau=24,
            time_t=1,
            is_single_dose=False,
            human_v1_L_per_kg=10 / 70,
            human_v2_L_per_kg=10 / 70,
            human_cl_L_per_hr_per_kg=10 / 70,
            human_cl2_L_per_hr_per_kg=10 / 70
        )
        dose_predictor.animal_body_weight = 20

        # Act
        dose_predictor.predict()

        # Assert
        self.assertEqual(0.75, round(dose_predictor.bioavailability, 2))
        self.assertEqual(3, round(dose_predictor.absorption_rate_constant, 2))
        self.assertEqual(2.38, round(dose_predictor.human_cl_L_per_hr_per_kg * 1000 / 60, 2))
        self.assertEqual(0.14, round(dose_predictor.human_v1_L_per_kg, 2))
        self.assertEqual(0.14, round(dose_predictor.human_v2_L_per_kg, 2))
        self.assertEqual(2.38, round(dose_predictor.human_cl2_L_per_hr_per_kg * 1000 / 60, 2))
        self.assertEqual(4.02, round(dose_predictor.target_dose_mg, 2))
        self.assertEqual(0.44, round(dose_predictor.time_to_max_concentration, 2))
        self.assertEqual(13.88, round(dose_predictor.max_concentration, 2))
        self.assertEqual(2, round(dose_predictor.mean_residence_time, 2))
        self.assertEqual(1.39, round(dose_predictor.half_life, 2))
        self.assertEqual(30.12, round(dose_predictor.auc_tau, 2))
        self.assertTrue(np.isnan(dose_predictor.auc_infinity))
        self.assertEqual(7.24, round(dose_predictor.volume_ligand_efficiency, 2))
        self.assertEqual(30, dose_predictor.animal_fraction_unbound)
        self.assertEqual(50, dose_predictor.human_fraction_unbound)

    def test_predict_one_comp_dose_with_human_values_should_predict_adp_parameters(self):
        # Arrange
        dose_predictor = DosePredictor(
            animal='RAT',
            pk_model='one_comp',
            parent_weight=10,
            bioavailability=0.75,
            absorption_rate_constant=3,
            human_fraction_unbound=50,
            animal_fraction_unbound=30,
            target_concentration=10,
            in_vitro_potency_uM=10,
            pk_target='Ctrough',
            tau=24,
            time_t=1,
            is_single_dose=False,
            human_v1_L_per_kg=10 / 70,
            human_cl_L_per_hr_per_kg=10 / 70
        )
        dose_predictor.animal_body_weight = 20

        # Act
        dose_predictor.predict()

        # Assert
        self.assertEqual(2.79, round(dose_predictor.target_dose_mg, 2))
        self.assertEqual(0.55, round(dose_predictor.time_to_max_concentration, 2))
        self.assertEqual(12.10, round(dose_predictor.max_concentration, 2))
        self.assertEqual(1, round(dose_predictor.mean_residence_time, 2))
        self.assertEqual(0.69, round(dose_predictor.half_life, 2))
        self.assertEqual(20.96, round(dose_predictor.auc_tau, 2))
        self.assertTrue(np.isnan(dose_predictor.auc_infinity))
        self.assertEqual(1, round(dose_predictor.elimination_rate_constant, 2))

    def test_should_calculate_props_should_return_boolean(self):
        # Arrange
        dose_predictor = DosePredictor(
            animal='RAT',
            pk_model='two_comp',
            parent_weight=10,
            bioavailability=10,
            absorption_rate_constant=10,
            human_fraction_unbound=50,
            animal_fraction_unbound=30,
            target_concentration=10,
            in_vitro_potency_uM=10,
            pk_target='Ctrough',
            tau=24,
            time_t=1,
            is_single_dose=False,
            human_v1_L_per_kg=10 / 70,
            human_v2_L_per_kg=10 / 70,
            human_cl_L_per_hr_per_kg=10 / 70,
            human_cl2_L_per_hr_per_kg=10 / 70
        )
        
        # Act/Assert - All parameters valid
        dose_predictor._calculate_unscaled_human_parameters()
        self.assertTrue(dose_predictor._should_calculate_pharmacokinetic_properties())

        # Act/Assert - Missing ka and f
        dose_predictor.absorption_rate_constant = np.nan
        dose_predictor.bioavailability = np.nan
        self.assertFalse(dose_predictor._should_calculate_pharmacokinetic_properties())
        self.assertTrue(any('ka or f is missing' in c for c in dose_predictor.execution_comments))

        # Act/Assert - One comp model with valid parameters
        dose_predictor.absorption_rate_constant = 10
        dose_predictor.bioavailability = 10
        dose_predictor.human_v2_L = np.nan
        dose_predictor.human_cl2_L_per_hr = np.nan
        dose_predictor.pk_model = "one_comp"
        self.assertTrue(dose_predictor._should_calculate_pharmacokinetic_properties())

        # Act/Assert - Two comp model missing peripheral parameters
        dose_predictor.pk_model = "two_comp"
        self.assertFalse(dose_predictor._should_calculate_pharmacokinetic_properties())

        # Act/Assert - Missing central parameters
        dose_predictor.human_cl_L_per_hr = np.nan
        dose_predictor.human_v1_L = np.nan
        self.assertFalse(dose_predictor._should_calculate_pharmacokinetic_properties())

    def test_predict_two_comp_dose_with_Cssavg_should_predict_adp_parameters(self):
        # Arrange
        with patch.object(DosePredictor, '_calculate_elimination_rate_constant', return_value=0.1):
            dose_predictor = DosePredictor(
                animal='RAT',
                pk_model='two_comp',
                parent_weight=10,
                bioavailability=0.5,
                absorption_rate_constant=1,
                human_fraction_unbound=50,
                animal_fraction_unbound=30,
                target_concentration=10,
                in_vitro_potency_uM=10,
                pk_target='Cssavg',
                tau=24,
                time_t=1,
                is_single_dose=False,
                human_v1_L_per_kg=10 / 70,
                human_cl_L_per_hr_per_kg=10 / 70,
                human_v2_L_per_kg=10 / 70,
                human_cl2_L_per_hr_per_kg=10 / 70
            )
            dose_predictor.animal_body_weight = 20

            # Act
            dose_predictor.predict()

        self.assertEqual(4.80, round(dose_predictor.target_dose_mg, 2))
        self.assertEqual(1.68, round(dose_predictor.time_to_max_concentration, 2))
        self.assertEqual(15.63, round(dose_predictor.max_concentration, 2))
        self.assertEqual(20, round(dose_predictor.mean_residence_time, 2))
        self.assertEqual(13.86, round(dose_predictor.half_life, 2))
        self.assertEqual(240.0, round(dose_predictor.auc_tau, 2))
        self.assertTrue(np.isnan(dose_predictor.auc_infinity))
        self.assertEqual(0.1, round(dose_predictor.elimination_rate_constant, 2))

    def test_predict_one_comp_dose_with_Cssavg_should_predict_adp_parameters(self):
        # Arrange
        with patch.object(DosePredictor, '_calculate_elimination_rate_constant', return_value=0.1):
            dose_predictor = DosePredictor(
                animal='RAT',
                pk_model='one_comp',
                parent_weight=10,
                bioavailability=0.5,
                absorption_rate_constant=1,
                human_fraction_unbound=50,
                animal_fraction_unbound=30,
                target_concentration=10,
                in_vitro_potency_uM=10,
                pk_target='Cssavg',
                tau=24,
                time_t=1,
                is_single_dose=False,
                human_v1_L_per_kg=10 / 70,
                human_cl_L_per_hr_per_kg=10 / 70
            )
            dose_predictor.animal_body_weight = 20

            # Act
            dose_predictor.predict()

        # Assert
        self.assertEqual(4.8, round(dose_predictor.target_dose_mg, 2))
        self.assertEqual(2.45, round(dose_predictor.time_to_max_concentration, 2))
        self.assertEqual(20.65, round(dose_predictor.max_concentration, 2))
        self.assertEqual(10, round(dose_predictor.mean_residence_time, 2))
        self.assertEqual(6.93, round(dose_predictor.half_life, 2))
        self.assertEqual(240.0, round(dose_predictor.auc_tau, 2))
        self.assertTrue(np.isnan(dose_predictor.auc_infinity))
        self.assertEqual(0.1, round(dose_predictor.elimination_rate_constant, 2))

    def test_calculate_human_pk_parameters_scales_all_parameters_for_two_comp(self):
        # Arrange
        dose_predictor = DosePredictor(
            animal='RAT',
            pk_model='two_comp',
            parent_weight=10,
            bioavailability=0.75,
            absorption_rate_constant=3,
            human_fraction_unbound=50,
            animal_fraction_unbound=30,
            target_concentration=10,
            in_vitro_potency_uM=10,
            pk_target='Ctrough',
            tau=24,
            time_t=1,
            is_single_dose=False,
            animal_v1_L_per_kg=0.23,
            animal_v2_L_per_kg=0.88,
            animal_cl_L_per_hr_per_kg=0.24,
            animal_cl2_L_per_hr_per_kg=0.24
        )

        # Act
        dose_predictor._calculate_human_pk_parameters()

        # Assert
        self.assertAlmostEqual(0.383, dose_predictor.human_v1_L_per_kg, 3)
        self.assertAlmostEqual(1.467, dose_predictor.human_v2_L_per_kg, 3)
        self.assertAlmostEqual(0.0608, dose_predictor.human_cl_L_per_hr_per_kg, 3)
        self.assertAlmostEqual(0.0978, dose_predictor.human_cl2_L_per_hr_per_kg, 3)

    def test_calculate_human_pk_parameters_scales_only_central_for_one_comp(self):
        # Arrange
        dose_predictor = DosePredictor(
            animal='RAT',
            pk_model='one_comp',
            parent_weight=10,
            bioavailability=0.75,
            absorption_rate_constant=3,
            human_fraction_unbound=50,
            animal_fraction_unbound=30,
            target_concentration=10,
            in_vitro_potency_uM=10,
            pk_target='Ctrough',
            tau=24,
            time_t=1,
            is_single_dose=False,
            animal_v1_L_per_kg=0.23,
            animal_cl_L_per_hr_per_kg=0.24
        )

        # Act
        dose_predictor._calculate_human_pk_parameters()

        # Assert
        self.assertAlmostEqual(0.383, dose_predictor.human_v1_L_per_kg, 3)
        self.assertAlmostEqual(0.0608, dose_predictor.human_cl_L_per_hr_per_kg, 3)
        self.assertTrue(np.isnan(dose_predictor.human_v2_L_per_kg))
        self.assertTrue(np.isnan(dose_predictor.human_cl2_L_per_hr_per_kg))

    def test_calculate_human_pk_parameters_does_not_override_existing_human_values(self):
        # Arrange
        dose_predictor = DosePredictor(
            animal='RAT',
            pk_model='one_comp',
            parent_weight=10,
            bioavailability=0.75,
            absorption_rate_constant=3,
            human_fraction_unbound=50,
            animal_fraction_unbound=30,
            target_concentration=10,
            in_vitro_potency_uM=10,
            pk_target='Ctrough',
            tau=24,
            time_t=1,
            is_single_dose=False,
            animal_v1_L_per_kg=0.23,
            animal_cl_L_per_hr_per_kg=0.24,
            human_v1_L_per_kg=0.5,
            human_cl_L_per_hr_per_kg=0.6
        )

        # Act
        dose_predictor._calculate_human_pk_parameters()

        # Assert
        self.assertEqual(0.5, dose_predictor.human_v1_L_per_kg)
        self.assertEqual(0.6, dose_predictor.human_cl_L_per_hr_per_kg)
        self.assertEqual(0.061, round(dose_predictor._scale_clearance_from_animal(dose_predictor.animal_cl_L_per_hr_per_kg), 3))

    def test_get_human_cl_with_invalid_data_should_return_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)

        # Act/Assert - No human_fraction_unbound
        dose_predictor.human_fraction_unbound = np.nan
        self.assertTrue(np.isnan(dose_predictor._scale_clearance_from_animal(dose_predictor.animal_cl_L_per_hr_per_kg)))

        # Act/Assert - No animal_fraction_unbound
        dose_predictor.human_fraction_unbound = 10
        dose_predictor.animal_fraction_unbound = np.nan
        self.assertTrue(np.isnan(dose_predictor._scale_clearance_from_animal(dose_predictor.animal_cl_L_per_hr_per_kg)))

    def test_scale_volume_from_animal_with_zero_animal_fup_adds_error(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.animal_fraction_unbound = 0

        # Act
        result = dose_predictor._scale_volume_from_animal(0.5)

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any("fup can't be zero" in c for c in dose_predictor.execution_comments))

    def test_scale_clearance_from_animal_with_zero_animal_fup_adds_error(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.animal_fraction_unbound = 0

        # Act
        result = dose_predictor._scale_clearance_from_animal(0.5)

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any("fup can't be zero" in c for c in dose_predictor.execution_comments))

    def test_scale_intercompartmental_clearance_from_animal_with_zero_animal_fup_adds_error(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.animal_fraction_unbound = 0

        # Act
        result = dose_predictor._scale_intercompartmental_clearance_from_animal(0.5)

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any("fup can't be zero" in c for c in dose_predictor.execution_comments))

    def test_calculate_vle_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L_per_kg = 1.0
        dose_predictor.human_v2_L_per_kg = 2.0
        dose_predictor.human_fraction_unbound = 0.5
        dose_predictor.in_vitro_potency_uM = 1e-6

        # Act
        result = dose_predictor._calculate_volume_ligand_efficiency()

        # Assert
        self.assertAlmostEqual(11.22, result, places=2)

    def test_calculate_vle_with_one_compartment_model(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L_per_kg = 1.0
        dose_predictor.human_v2_L_per_kg = np.nan
        dose_predictor.human_fraction_unbound = 0.5
        dose_predictor.in_vitro_potency_uM = 1.0

        # Act
        result = dose_predictor._calculate_volume_ligand_efficiency()

        # Assert
        total_vd = 1.0 + 0
        unbound_vd = total_vd / 0.5
        expected = -math.log10(1.0 * 1e-6) - math.log10(unbound_vd)
        self.assertAlmostEqual(expected, result, places=2)

    def test_calculate_target_dose_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        scalar = 2.0

        # Act
        result = dose_predictor._calculate_target_dose(scalar)

        # Assert
        expected = 2.0 * 1 * (dose_predictor.parent_weight / 1000)
        self.assertEqual(expected, result)

    def test_calculate_target_dose_with_none_scaling_factor_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)

        # Act
        result = dose_predictor._calculate_target_dose(None)

        # Assert
        self.assertTrue(np.isnan(result))

    def test_calculate_c_t_one_comp_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.elimination_rate_constant = 0.1
        dose_predictor.absorption_rate_constant = 0.5
        dose_predictor.is_single_dose = True
        A = 1.0
        t = 1.0

        # Act
        result = dose_predictor._calculate_concentration_at_time_one_compartment(A, t)

        # Assert
        expected = A * (np.exp(-0.1 * t) - np.exp(-0.5 * t))
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_t_max_one_comp_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.elimination_rate_constant = 0.1
        dose_predictor.absorption_rate_constant = 0.5
        dose_predictor.is_single_dose = True

        # Act
        result = dose_predictor._calculate_time_to_max_one_compartment()

        # Assert
        expected = np.log(0.5 / 0.1) / (0.5 - 0.1)
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_auc_tau_one_comp_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.elimination_rate_constant = 0.1
        dose_predictor.absorption_rate_constant = 0.5
        dose_predictor.tau = 24
        dose_predictor.is_single_dose = False
        A = 1.0

        # Act
        result = dose_predictor._calculate_auc_tau_one_compartment(A)

        # Assert
        expected = A * (1 / 0.1 - 1 / 0.5)
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_c_t_two_comp_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.absorption_rate_constant = 0.5
        dose_predictor.is_single_dose = True
        A = 1.0
        B = 0.5
        alpha = 0.2
        beta = 0.05
        t = 1.0

        # Act
        result = dose_predictor._calculate_concentration_at_time_two_compartment(A, B, alpha, beta, t)

        # Assert
        expected = A * np.exp(-alpha * t) + B * np.exp(-beta * t) - (A + B) * np.exp(-0.5 * t)
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_t_max_two_comp_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.absorption_rate_constant = 1
        dose_predictor.tau = 12
        dose_predictor.is_single_dose = False

        # Act/Assert
        t_max = dose_predictor._calculate_time_to_max_two_compartment(alpha=0.5, beta=0.1, coefficient_a=-1.25, coefficient_b=1.25)
        self.assertEqual(3.1338, round(t_max, 4))

        # Arrange
        dose_predictor.is_single_dose = True

        # Act/Assert
        t_max = dose_predictor._calculate_time_to_max_two_compartment(alpha=0.5, beta=0.1, coefficient_a=-1.25, coefficient_b=1.25)
        self.assertEqual(4.0236, round(t_max, 4))

        # Arrange
        dose_predictor.tau = 168
        dose_predictor.is_single_dose = False

        # Act/Assert
        t_max = dose_predictor._calculate_time_to_max_two_compartment(alpha=0.5, beta=0.1, coefficient_a=-1.25, coefficient_b=1.25)
        self.assertEqual(4.0236, round(t_max, 4))

        # Arrange
        dose_predictor.is_single_dose = True

        # Act/Assert
        t_max = dose_predictor._calculate_time_to_max_two_compartment(alpha=0.5, beta=0.1, coefficient_a=-1.25, coefficient_b=1.25)
        self.assertEqual(4.0236, round(t_max, 4))

        # Arrange
        dose_predictor.tau = 168
        dose_predictor.is_single_dose = False

        # Act/Assert
        auc_tau = dose_predictor._calculate_auc_tau_two_compartment(coefficient_a=-1.25, coefficient_b=1.25, alpha=0.5, beta=0.1)
        self.assertEqual(10, round(auc_tau, 2))

        # Arrange
        dose_predictor.is_single_dose = True

        # Act/Assert
        auc_tau = dose_predictor._calculate_auc_tau_two_compartment(coefficient_a=-1.25, coefficient_b=1.25, alpha=0.5, beta=0.1)
        self.assertEqual(10, round(auc_tau, 3))

    def test_calculate_auc_tau_two_comp_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.absorption_rate_constant = 1
        dose_predictor.tau = 12
        dose_predictor.is_single_dose = False

        # Act
        auc_tau = dose_predictor._calculate_auc_tau_two_compartment(coefficient_a=-1.25, coefficient_b=1.25, alpha=0.5, beta=0.1)

        # Assert
        self.assertEqual(10, round(auc_tau, 2))

    def test_calculate_rss_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.tau = 24
        param = 0.1

        # Act
        result = dose_predictor._calculate_accumulation_ratio(param)

        # Assert
        expected = 1 / (1 - np.exp(-param * 24))
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_A_prime_one_comp_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 10.0
        dose_predictor.absorption_rate_constant = 0.5
        dose_predictor.elimination_rate_constant = 0.1
        dose_predictor.bioavailability = 0.8

        # Act
        result = dose_predictor._calculate_coefficient_a_one_compartment()

        # Assert
        expected = (0.8 * 1 / 10.0) * (0.5 / (0.5 - 0.1))
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_A_prime_two_comp_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 10.0
        dose_predictor.absorption_rate_constant = 0.5
        dose_predictor.bioavailability = 0.8
        alpha = 0.2
        beta = 0.05
        k21 = 0.1

        # Act
        result = dose_predictor._calculate_coefficient_a_two_compartment(alpha, beta, k21)

        # Assert
        expected = (0.8 * 1 / 10.0) * ((alpha - k21) / (alpha - beta)) * (0.5 / (0.5 - alpha))
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_B_prime_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 10.0
        dose_predictor.absorption_rate_constant = 0.5
        dose_predictor.bioavailability = 0.8
        alpha = 0.2
        beta = 0.05
        k21 = 0.1

        # Act
        result = dose_predictor._calculate_coefficient_b(alpha, beta, k21)

        # Assert
        expected = (0.8 * 1 / 10.0) * ((k21 - beta) / (alpha - beta)) * (0.5 / (0.5 - beta))
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_auc_inf_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_cl_L_per_hr = 1.0
        dose_predictor.bioavailability = 0.8
        dose_predictor.is_single_dose = True

        # Act
        result = dose_predictor._calculate_auc_infinity()

        # Assert
        expected = 1 * 0.8 / 1.0
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_k10_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 10.0
        dose_predictor.human_cl_L_per_hr = 1.0

        # Act
        result = dose_predictor._calculate_elimination_rate_constant()

        # Assert
        expected = 1.0 / 10.0
        self.assertEqual(expected, result)

    def test_calculate_k12_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 10.0
        dose_predictor.human_cl2_L_per_hr = 0.5

        # Act
        result = dose_predictor._calculate_k12()

        # Assert
        expected = 0.5 / 10.0
        self.assertEqual(expected, result)

    def test_calculate_k21_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v2_L = 20.0
        dose_predictor.human_cl2_L_per_hr = 0.5

        # Act
        result = dose_predictor._calculate_k21()

        # Assert
        expected = 0.5 / 20.0
        self.assertEqual(expected, result)

    def test_is_valid_should_return_correct_boolean(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)

        # Act/Assert
        self.assertTrue(dose_predictor._is_valid_value(1.0))
        self.assertTrue(dose_predictor._is_valid_value(0))
        self.assertTrue(dose_predictor._is_valid_value(-1.0))
        self.assertFalse(dose_predictor._is_valid_value(np.nan))
        self.assertTrue(dose_predictor._is_valid_value(None))

    def test_calculate_human_cl_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        animal_cl = 0.1  # L/hr/kg

        # Act
        result = dose_predictor._scale_clearance_from_animal(animal_cl)

        # Assert
        expected = ((0.1 / 30) * dose_predictor.animal_single_species_allometry) * 10  # human_fraction_unbound=10, HUMAN_BW=70
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_human_cl2_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        animal_cl2 = 0.05  # L/hr/kg

        # Act
        result = dose_predictor._scale_intercompartmental_clearance_from_animal(animal_cl2)

        # Assert
        expected = ((0.05 * dose_predictor.animal_body_weight / 30) * ((70 / dose_predictor.animal_body_weight) ** 0.75)) * 10 / 70
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_human_v_should_return_correct_result(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        animal_V = 1.0  # L/kg

        # Act
        result = dose_predictor._scale_volume_from_animal(animal_V)

        # Assert
        expected = (1.0 / 30) * 10
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_alpha_should_return_correct_result(self):
        # Act
        result = DosePredictor._calculate_alpha(0.1, 0.05, 0.02)

        # Assert
        expected = 0.5 * (0.1 + 0.05 + 0.02 + math.sqrt((0.1 + 0.05 + 0.02) ** 2 - 4 * 0.1 * 0.02))
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_beta_should_return_correct_result(self):
        # Act
        result = DosePredictor._calculate_beta(0.1, 0.05, 0.02)

        # Assert
        expected = 0.5 * (0.1 + 0.05 + 0.02 - math.sqrt((0.1 + 0.05 + 0.02) ** 2 - 4 * 0.1 * 0.02))
        self.assertAlmostEqual(expected, result, places=5)

    def test_calculate_coefficient_a_one_compartment_with_zero_v1_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 0

        # Act
        result = dose_predictor._calculate_coefficient_a_one_compartment()

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any('zero value found for V1' in c for c in dose_predictor.execution_comments))

    def test_calculate_coefficient_a_one_compartment_with_equal_ka_ke_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.absorption_rate_constant = 0.5
        dose_predictor.elimination_rate_constant = 0.5
        dose_predictor.human_v1_L = 10.0

        # Act
        result = dose_predictor._calculate_coefficient_a_one_compartment()

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any('(ka - ke) == 0' in c for c in dose_predictor.execution_comments))

    def test_calculate_coefficient_a_two_compartment_with_zero_v1_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 0

        # Act
        result = dose_predictor._calculate_coefficient_a_two_compartment(0.2, 0.05, 0.1)

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any('zero value found for V1' in c for c in dose_predictor.execution_comments))

    def test_calculate_coefficient_a_two_compartment_with_equal_alpha_beta_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 10.0
        alpha = 0.2
        beta = 0.2

        # Act
        result = dose_predictor._calculate_coefficient_a_two_compartment(alpha, beta, 0.1)

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any('zero value found for (alpha - beta)' in c for c in dose_predictor.execution_comments))

    def test_calculate_coefficient_a_two_compartment_with_equal_ka_alpha_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 10.0
        dose_predictor.absorption_rate_constant = 0.2

        # Act
        result = dose_predictor._calculate_coefficient_a_two_compartment(0.2, 0.05, 0.1)

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any('zero value found for (ka - alpha)' in c for c in dose_predictor.execution_comments))

    def test_calculate_coefficient_b_with_zero_v1_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 0

        # Act
        result = dose_predictor._calculate_coefficient_b(0.2, 0.05, 0.1)

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any('zero value found for V1' in c for c in dose_predictor.execution_comments))

    def test_calculate_coefficient_b_with_equal_alpha_beta_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 10.0

        # Act
        result = dose_predictor._calculate_coefficient_b(0.2, 0.2, 0.1)

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any('zero value found for (alpha - beta)' in c for c in dose_predictor.execution_comments))

    def test_calculate_coefficient_b_with_equal_ka_beta_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 10.0
        dose_predictor.absorption_rate_constant = 0.05

        # Act
        result = dose_predictor._calculate_coefficient_b(0.2, 0.05, 0.1)

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any('zero value found for (ka - beta)' in c for c in dose_predictor.execution_comments))

    def test_calculate_auc_infinity_with_zero_clearance_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_cl_L_per_hr = 0
        dose_predictor.is_single_dose = True

        # Act
        result = dose_predictor._calculate_auc_infinity()

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any('zero value found for cl' in c for c in dose_predictor.execution_comments))

    def test_calculate_auc_infinity_with_multiple_doses_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_cl_L_per_hr = 1.0
        dose_predictor.is_single_dose = False

        # Act
        result = dose_predictor._calculate_auc_infinity()

        # Assert
        self.assertTrue(np.isnan(result))

    def test_calculate_elimination_rate_constant_with_zero_v1_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 0
        dose_predictor.human_cl_L_per_hr = 1.0

        # Act
        result = dose_predictor._calculate_elimination_rate_constant()

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any('zero value found for V1' in c for c in dose_predictor.execution_comments))

    def test_calculate_k12_with_zero_v1_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v1_L = 0
        dose_predictor.human_cl2_L_per_hr = 0.5

        # Act
        result = dose_predictor._calculate_k12()

        # Assert
        self.assertTrue(np.isnan(result))
        self.assertTrue(any('zero value found for V1' in c for c in dose_predictor.execution_comments))

    def test_calculate_k21_with_zero_v2_returns_nan(self):
        # Arrange
        dose_predictor = deepcopy(self.example_dose_predictor)
        dose_predictor.human_v2_L = 0
        dose_predictor.human_cl2_L_per_hr = 0.5

        # Act
        result = dose_predictor._calculate_k21()

        # Assert
        self.assertTrue(np.isnan(result))

    def test_calculate_unscaled_human_parameters_converts_to_absolute_values(self):
        # Arrange
        dose_predictor = DosePredictor(
            animal='RAT',
            pk_model='two_comp',
            parent_weight=10,
            bioavailability=0.75,
            absorption_rate_constant=3,
            human_fraction_unbound=50,
            animal_fraction_unbound=30,
            target_concentration=10,
            in_vitro_potency_uM=10,
            pk_target='Ctrough',
            tau=24,
            time_t=1,
            is_single_dose=False,
            human_v1_L_per_kg=0.1,
            human_v2_L_per_kg=0.2,
            human_cl_L_per_hr_per_kg=0.05,
            human_cl2_L_per_hr_per_kg=0.03
        )

        # Act
        dose_predictor._calculate_unscaled_human_parameters()

        # Assert
        self.assertEqual(0.1 * 70, dose_predictor.human_v1_L)
        self.assertEqual(0.2 * 70, dose_predictor.human_v2_L)
        self.assertEqual(0.05 * 70, dose_predictor.human_cl_L_per_hr)
        self.assertEqual(0.03 * 70, dose_predictor.human_cl2_L_per_hr)
