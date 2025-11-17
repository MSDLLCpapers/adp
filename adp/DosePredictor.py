import math
from typing import List, Optional

import numpy as np
from scipy.optimize import root_scalar

from .constants import get_default_body_weight_and_ssa, unit_dose, HUMAN_BW


class DosePredictor:
    """Predicts human dose requirements from preclinical PK data.
    
    This class implements dose prediction using one-compartment or two-compartment
    pharmacokinetic models, supporting both single-dose and steady-state scenarios.

    Units:
        - Volumes: L/kg (liters per kilogram body weight)
        - Clearances: L/hr/kg (liters per hour per kilogram body weight)
        - Concentrations: μM (micromolar)
        - Time: hr (hours)
        - Dose: mg (milligrams)
        - Molecular weight: g/mol (grams per mole)
    """

    def __init__(self,
                 animal: str,
                 pk_model: str,
                 parent_weight: float,
                 bioavailability: float,
                 absorption_rate_constant: float,
                 human_fraction_unbound: float,
                 animal_fraction_unbound: float,
                 target_concentration: float,
                 in_vitro_potency_uM: float,
                 pk_target: str,
                 tau: float,
                 time_t: float,
                 is_single_dose: bool,
                 animal_v1_L_per_kg: Optional[float] = None,
                 animal_v2_L_per_kg: Optional[float] = None,
                 animal_cl_L_per_hr_per_kg: Optional[float] = None,
                 animal_cl2_L_per_hr_per_kg: Optional[float] = None,
                 human_v1_L_per_kg: Optional[float] = None,
                 human_v2_L_per_kg: Optional[float] = None,
                 human_cl_L_per_hr_per_kg: Optional[float] = None,
                 human_cl2_L_per_hr_per_kg: Optional[float] = None
                 ):
        """Initialize DosePredictor with study parameters and PK data.
        
        Args:
            animal: Source animal species for PK data. Supported: 'RAT', 'DOG', 'MONKEY', 'MOUSE'
            pk_model: Pharmacokinetic model to use. Either 'NCA', 'one_comp' or 'two_comp'
            parent_weight: Molecular weight of parent compound (g/mol)
            bioavailability: Fraction of dose reaching systemic circulation (0-1)
            absorption_rate_constant: First-order absorption rate constant ka (1/hr)
            human_fraction_unbound: Fraction unbound in human plasma (0-1)
            animal_fraction_unbound: Fraction unbound in animal plasma (0-1)
            target_concentration: Target plasma concentration to achieve (μM)
            in_vitro_potency_uM: In vitro EC50 or IC50 potency (μM)
            pk_target: PK exposure metric to target.
                       Options: 'Cssavg' (average steady-state concentration),
                                'Ctrough' (trough concentration)
            tau: Dosing interval (hr)
            time_t: Time point for concentration target evaluation (hr)
            is_single_dose: True for single-dose, False for steady-state predictions
            animal_v1_L_per_kg: Animal central volume of distribution (L/kg). Required if human_v1_L_per_kg not provided
            animal_v2_L_per_kg: Animal peripheral volume (L/kg). Required for two_comp if human_v2_L_per_kg not provided
            animal_cl_L_per_hr_per_kg: Animal clearance (L/hr/kg). Required if human_cl_L_per_hr_per_kg not provided
            animal_cl2_L_per_hr_per_kg: Animal intercompartmental clearance (L/hr/kg). Required for two_comp if human_cl2_L_per_hr_per_kg not provided
            human_v1_L_per_kg: Human central volume (L/kg). If not provided, scaled from animal data
            human_v2_L_per_kg: Human peripheral volume (L/kg). If not provided, scaled from animal data (two_comp only)
            human_cl_L_per_hr_per_kg: Human clearance (L/hr/kg). If not provided, scaled from animal data
            human_cl2_L_per_hr_per_kg: Human intercompartmental clearance (L/hr/kg). If not provided, scaled from animal data (two_comp only)
        """

        self.animal = animal
        self.pk_model = pk_model
        self.parent_weight = parent_weight

        # Animal PK parameters (L/kg and L/hr/kg)
        self.animal_v1_L_per_kg = animal_v1_L_per_kg
        self.animal_v2_L_per_kg = animal_v2_L_per_kg
        self.animal_cl_L_per_hr_per_kg = animal_cl_L_per_hr_per_kg
        self.animal_cl2_L_per_hr_per_kg = animal_cl2_L_per_hr_per_kg

        # Human PK parameters (L/kg and L/hr/kg)
        self.human_v1_L_per_kg = human_v1_L_per_kg if human_v1_L_per_kg is not None else np.nan
        self.human_v2_L_per_kg = human_v2_L_per_kg if human_v2_L_per_kg is not None else np.nan
        self.human_cl_L_per_hr_per_kg = human_cl_L_per_hr_per_kg if human_cl_L_per_hr_per_kg is not None else np.nan
        self.human_cl2_L_per_hr_per_kg = human_cl2_L_per_hr_per_kg if human_cl2_L_per_hr_per_kg is not None else np.nan

        self.execution_comments: List[str] = []

        # Program parameters
        self.pk_target = pk_target
        self.tau = tau
        self.time_t = time_t
        self.is_single_dose = is_single_dose

        # Pre-calculated values
        self.bioavailability = bioavailability
        self.absorption_rate_constant = absorption_rate_constant
        self.human_fraction_unbound = human_fraction_unbound if human_fraction_unbound else np.nan
        self.animal_fraction_unbound = animal_fraction_unbound if animal_fraction_unbound else np.nan
        self.target_concentration = target_concentration if target_concentration else np.nan
        self.in_vitro_potency_uM = in_vitro_potency_uM if in_vitro_potency_uM else np.nan

        # Organism-specific constants
        self.animal_body_weight, self.animal_single_species_allometry = get_default_body_weight_and_ssa(animal)
        self.human_body_weight, self.human_single_species_allometry = get_default_body_weight_and_ssa("HUMAN")

        # Calculated values (initialized as NaN)
        self.volume_ligand_efficiency = np.nan
        self.elimination_rate_constant = np.nan
        self.target_dose_mg = np.nan
        self.time_to_max_concentration = np.nan
        self.max_concentration = np.nan
        self.mean_residence_time = np.nan
        self.half_life = np.nan
        self.auc_tau = np.nan
        self.auc_infinity = np.nan

    def add_comment(self, comment: str) -> None:
        """Add an execution comment if not already present.
        
        Args:
            comment: Comment message to add
        """
        if comment not in self.execution_comments:
            self.execution_comments.append(comment)

    def predict(self) -> None:
        """Execute the complete dose prediction workflow.
        
        This method performs the following steps:
        1. Scales animal PK parameters to human (if not directly provided)
        2. Converts per-kg parameters to absolute values
        3. Calculates volume ligand efficiency (VLE)
        4. Validates all required parameters are available
        5. Computes pharmacokinetic properties based on model type
        6. Determines target dose to achieve desired exposure
        
        After calling this method, all instance attributes are populated with
        prediction results, including:
        - target_dose_mg: Predicted human dose
        - half_life: Elimination half-life
        - max_concentration: Peak concentration
        - auc_tau: Area under curve over dosing interval
        - execution_comments: Any warnings or errors encountered
        
        Note:
            This method modifies the instance in-place and does not return a value.
            If required PK parameters are missing, calculation stops early and
            execution_comments will contain error messages.
        """
        self._calculate_human_pk_parameters()
        self._calculate_unscaled_human_parameters()
        self.volume_ligand_efficiency = self._calculate_volume_ligand_efficiency()

        if not self._should_calculate_pharmacokinetic_properties():
            return

        self.elimination_rate_constant = self._calculate_elimination_rate_constant()

        if self.pk_model == "two_comp":
            self._calculate_two_compartment_parameters()
        else:
            self._calculate_one_compartment_parameters()

    def _calculate_human_pk_parameters(self) -> None:
        """Calculate human PK parameters from animal data using allometric scaling.
        
        If human parameters are not directly provided, this method scales them from
        animal PK data using appropriate allometric scaling methods:
        - V1, V2: Scaled using fraction unbound correction
        - CL: Scaled using fraction unbound and single-species allometry (SSA)
        - CL2: Scaled using fraction unbound and body weight-based allometry
        
        Parameters are only calculated if:
        1. Human parameter is not already valid (not NaN)
        2. Corresponding animal parameter is available
        3. For two-compartment model parameters (V2, CL2), pk_model is 'two_comp'
        """
        if not self._is_valid_value(self.human_v1_L_per_kg) and self.animal_v1_L_per_kg:
            self.human_v1_L_per_kg = self._scale_volume_from_animal(self.animal_v1_L_per_kg)
        if self.pk_model == "two_comp" and not self._is_valid_value(self.human_v2_L_per_kg) and self.animal_v2_L_per_kg:
            self.human_v2_L_per_kg = self._scale_volume_from_animal(self.animal_v2_L_per_kg)
        if not self._is_valid_value(self.human_cl_L_per_hr_per_kg) and self.animal_cl_L_per_hr_per_kg:
            self.human_cl_L_per_hr_per_kg = self._scale_clearance_from_animal(self.animal_cl_L_per_hr_per_kg)
        if self.pk_model == "two_comp" and not self._is_valid_value(
                self.human_cl2_L_per_hr_per_kg) and self.animal_cl2_L_per_hr_per_kg:
            self.human_cl2_L_per_hr_per_kg = self._scale_intercompartmental_clearance_from_animal(
                self.animal_cl2_L_per_hr_per_kg)

    def _calculate_unscaled_human_parameters(self) -> None:
        """Convert human PK parameters from per-kg basis to absolute values.
        
        Multiplies all per-kg parameters by standard human body weight (70 kg)
        to obtain absolute values in L and L/hr.
        """
        self.human_v1_L = self.human_v1_L_per_kg * HUMAN_BW
        self.human_v2_L = self.human_v2_L_per_kg * HUMAN_BW
        self.human_cl_L_per_hr = self.human_cl_L_per_hr_per_kg * HUMAN_BW
        self.human_cl2_L_per_hr = self.human_cl2_L_per_hr_per_kg * HUMAN_BW

    def _calculate_one_compartment_parameters(self) -> None:
        """Calculate PK parameters and dose for one-compartment model.
        
        Computes all pharmacokinetic metrics for a one-compartment model with
        first-order absorption and elimination:
        - Pre-exponential coefficient A
        - AUC over dosing interval
        - Target dose to achieve desired concentration
        - Time to maximum concentration (tmax)
        - Maximum concentration (Cmax)
        - Mean residence time (MRT) and half-life
        - AUC to infinity (single dose only)
        
        Results are stored in instance attributes.
        """
        coefficient_a = self._calculate_coefficient_a_one_compartment()
        auc_tau_unit_dose = self._calculate_auc_tau_one_compartment(coefficient_a)

        if self.pk_target == "Cssavg":
            target_pk_concentration = auc_tau_unit_dose / self.tau
        else:
            target_pk_concentration = self._calculate_concentration_at_time_one_compartment(
                coefficient_a, self.time_t)

        dose_scaling_factor = self.target_concentration / target_pk_concentration
        self.target_dose_mg = self._calculate_target_dose(dose_scaling_factor)
        self.time_to_max_concentration = self._calculate_time_to_max_one_compartment()
        self.max_concentration = self._calculate_concentration_at_time_one_compartment(
            coefficient_a, self.time_to_max_concentration) * dose_scaling_factor
        self.mean_residence_time = 1 / self.elimination_rate_constant
        self.half_life = np.log(2) * self.mean_residence_time
        self.auc_tau = auc_tau_unit_dose * dose_scaling_factor
        self.auc_infinity = self._calculate_auc_infinity() * dose_scaling_factor

    def _calculate_two_compartment_parameters(self) -> None:
        """Calculate PK parameters and dose for two-compartment model.
        
        Computes all pharmacokinetic metrics for a two-compartment model with
        first-order absorption, distribution, and elimination:
        - Micro rate constants (k12, k21)
        - Macro rate constants (alpha, beta)
        - Pre-exponential coefficients (A, B)
        - AUC over dosing interval
        - Target dose to achieve desired concentration
        - Time to maximum concentration (tmax) via root finding
        - Maximum concentration (Cmax)
        - Mean residence time (MRT) and half-life
        - AUC to infinity (single dose only)
        
        Results are stored in instance attributes.
        """
        k12 = self._calculate_k12()
        k21 = self._calculate_k21()
        alpha = self._calculate_alpha(self.elimination_rate_constant, k12, k21)
        beta = self._calculate_beta(self.elimination_rate_constant, k12, k21)
        coefficient_a = self._calculate_coefficient_a_two_compartment(alpha, beta, k21)
        coefficient_b = self._calculate_coefficient_b(alpha, beta, k21)
        auc_tau_unit_dose = self._calculate_auc_tau_two_compartment(
            coefficient_a, coefficient_b, alpha, beta)

        if self.pk_target == "Cssavg":
            target_pk_concentration = auc_tau_unit_dose / self.tau
        else:
            target_pk_concentration = self._calculate_concentration_at_time_two_compartment(
                coefficient_a, coefficient_b, alpha, beta, self.time_t)

        dose_scaling_factor = self.target_concentration / target_pk_concentration
        self.target_dose_mg = self._calculate_target_dose(dose_scaling_factor)
        self.time_to_max_concentration = self._calculate_time_to_max_two_compartment(
            alpha, beta, coefficient_a, coefficient_b)
        self.max_concentration = self._calculate_concentration_at_time_two_compartment(
            coefficient_a, coefficient_b, alpha, beta, self.time_to_max_concentration) * dose_scaling_factor
        self.mean_residence_time = 1 / alpha + 1 / beta - 1 / k21
        self.half_life = np.log(2) * self.mean_residence_time
        self.auc_tau = auc_tau_unit_dose * dose_scaling_factor
        self.auc_infinity = self._calculate_auc_infinity() * dose_scaling_factor
        self.elimination_rate_constant = alpha * beta / k21

    def _calculate_volume_ligand_efficiency(self) -> float:
        """Calculate volume ligand efficiency metric.
        
        VLE combines potency and distribution properties to assess drug efficiency:
        VLE = -log10(EC50) - log10(Vd,u)
        
        where Vd,u is the unbound volume of distribution:
        Vd,u = (V1 + V2) / fu
        
        Higher VLE indicates better efficiency (higher potency and/or smaller
        unbound volume of distribution).
        
        Returns:
            Volume ligand efficiency value. Returns NaN if required parameters
            are missing or invalid.
        """
        central_volume = np.nan if np.isnan(self.human_v1_L_per_kg) else self.human_v1_L_per_kg
        peripheral_volume = 0 if np.isnan(self.human_v2_L_per_kg) else self.human_v2_L_per_kg
        total_volume_distribution = central_volume + peripheral_volume
        unbound_volume_distribution = total_volume_distribution / self.human_fraction_unbound
        ec50_M = self.in_vitro_potency_uM * 1e-6
        return -math.log10(ec50_M) - math.log10(unbound_volume_distribution)

    def _should_calculate_pharmacokinetic_properties(self) -> bool:
        """Validate that all required parameters are available for PK calculations.
        
        Checks that essential parameters are not NaN:
        - Absorption rate constant (ka) and bioavailability (F)
        - Human clearance (CL) and central volume (V1)
        - For two-compartment: human V2 and CL2
        
        Returns:
            True if all required parameters are valid, False otherwise.
            Adds error comments if parameters are missing.
        """
        if np.isnan([self.absorption_rate_constant, self.bioavailability]).any():
            self.add_comment("ERROR: ka or f is missing")
            return False
        elif np.isnan([self.human_cl_L_per_hr, self.human_v1_L]).any():
            return False
        elif self.pk_model == "two_comp" and np.isnan([self.human_v2_L, self.human_cl2_L_per_hr]).any():
            return False
        return True

    def _calculate_target_dose(self, scaling_factor: float) -> float:
        """Calculate target dose based on scaling factor and parent molecular weight.
        
        Args:
            scaling_factor: Ratio of target to predicted concentration.
            
        Returns:
            Target dose in mg.
        """
        if scaling_factor is not None:
            return unit_dose * scaling_factor * (self.parent_weight / 1000)
        return np.nan

    def _calculate_concentration_at_time_one_compartment(self, coefficient_a: float, time: float) -> float:
        """Calculate plasma concentration at specific time for one-compartment model.
        
        For extravascular dosing with first-order absorption:
        C(t) = A × [Rss,ke × exp(-ke × t) - Rss,ka × exp(-ka × t)]
        
        where Rss is the steady-state accumulation ratio (1.0 for single dose).
        
        Args:
            coefficient_a: Pre-exponential coefficient A
            time: Time point for concentration calculation (hr)
            
        Returns:
            Plasma concentration at time t (μM) for unit dose
        """
        rss_ke = 1 if self.is_single_dose else self._calculate_accumulation_ratio(self.elimination_rate_constant)
        rss_ka = 1 if self.is_single_dose else self._calculate_accumulation_ratio(self.absorption_rate_constant)
        elimination_term = rss_ke * np.exp(-self.elimination_rate_constant * time)
        absorption_term = rss_ka * np.exp(-self.absorption_rate_constant * time)
        return coefficient_a * (elimination_term - absorption_term)

    def _calculate_time_to_max_one_compartment(self) -> float:
        """Calculate time to maximum concentration for one-compartment model.
        
        For extravascular dosing:
        tmax = ln(ka × Rss,ka / ke × Rss,ke) / (ka - ke)
        
        Returns:
            Time to maximum concentration (hr)
        """
        rss_ke = 1 if self.is_single_dose else self._calculate_accumulation_ratio(self.elimination_rate_constant)
        rss_ka = 1 if self.is_single_dose else self._calculate_accumulation_ratio(self.absorption_rate_constant)
        return np.log(self.absorption_rate_constant * rss_ka / self.elimination_rate_constant / rss_ke) / (
                self.absorption_rate_constant - self.elimination_rate_constant)

    def _calculate_auc_tau_one_compartment(self, coefficient_a: float) -> float:
        """Calculate AUC over dosing interval for one-compartment model.
        
        For single dose:
        AUC(0-τ) = A × [(exp(-ka × τ)/ka - exp(-ke × τ)/ke) - (1/ka - 1/ke)]
        
        For steady state:
        AUC(0-τ) = A × (1/ke - 1/ka)
        
        Args:
            coefficient_a: Pre-exponential coefficient A
            
        Returns:
            Area under the concentration-time curve over dosing interval (μM·hr)
            for unit dose
        """
        if self.is_single_dose:
            exp_term = (np.exp(-self.absorption_rate_constant * self.tau) / self.absorption_rate_constant -
                        np.exp(-self.elimination_rate_constant * self.tau) / self.elimination_rate_constant)
            constant_term = 1 / self.absorption_rate_constant - 1 / self.elimination_rate_constant
            return coefficient_a * (exp_term - constant_term)
        return coefficient_a * (1 / self.elimination_rate_constant - 1 / self.absorption_rate_constant)

    def _calculate_concentration_at_time_two_compartment(self, coefficient_a: float, coefficient_b: float,
                                                         alpha: float, beta: float, time: float) -> float:
        """Calculate plasma concentration at specific time for two-compartment model.
        
        For extravascular dosing with two-compartment distribution:
        C(t) = A × Rss,α × exp(-α × t) + B × Rss,β × exp(-β × t) 
               - (A + B) × Rss,ka × exp(-ka × t)
        
        Args:
            coefficient_a: Pre-exponential coefficient A
            coefficient_b: Pre-exponential coefficient B
            alpha: Fast distribution/elimination rate constant (1/hr)
            beta: Slow distribution/elimination rate constant (1/hr)
            time: Time point for concentration calculation (hr)
            
        Returns:
            Plasma concentration at time t (μM) for unit dose
        """
        rss_alpha = 1 if self.is_single_dose else self._calculate_accumulation_ratio(alpha)
        rss_beta = 1 if self.is_single_dose else self._calculate_accumulation_ratio(beta)
        rss_ka = 1 if self.is_single_dose else self._calculate_accumulation_ratio(self.absorption_rate_constant)

        alpha_term = coefficient_a * rss_alpha * np.exp(-alpha * time)
        beta_term = coefficient_b * rss_beta * np.exp(-beta * time)
        absorption_term = (coefficient_a + coefficient_b) * rss_ka * np.exp(-self.absorption_rate_constant * time)

        return alpha_term + beta_term - absorption_term

    def _calculate_time_to_max_two_compartment(self, alpha: float, beta: float,
                                               coefficient_a: float, coefficient_b: float) -> float:
        """Calculate time to maximum concentration for two-compartment model.
        
        Solves for tmax by finding the root of the derivative:
        dC/dt = -α × A × Rss,α × exp(-α × t) - β × B × Rss,β × exp(-β × t)
                + ka × (A + B) × Rss,ka × exp(-ka × t) = 0
        
        Uses the TOMS748 root-finding algorithm with bracketing.
        
        Args:
            alpha: Fast distribution/elimination rate constant (1/hr)
            beta: Slow distribution/elimination rate constant (1/hr)
            coefficient_a: Pre-exponential coefficient A
            coefficient_b: Pre-exponential coefficient B
            
        Returns:
            Time to maximum concentration (hr). If root finding does not converge,
            adds a warning comment and returns the found root.
        """
        rss_alpha = 1 if self.is_single_dose else self._calculate_accumulation_ratio(alpha)
        rss_beta = 1 if self.is_single_dose else self._calculate_accumulation_ratio(beta)
        rss_ka = 1 if self.is_single_dose else self._calculate_accumulation_ratio(self.absorption_rate_constant)

        alpha_term = alpha * coefficient_a * rss_alpha
        beta_term = beta * coefficient_b * rss_beta
        absorption_term = self.absorption_rate_constant * (coefficient_a + coefficient_b) * rss_ka

        def objective_function(time, alpha, beta, ka, alpha_term, beta_term, ka_term):
            return (alpha_term * np.exp(-alpha * time) +
                    beta_term * np.exp(-beta * time) -
                    ka_term * np.exp(-ka * time))

        upper_bound_tmax = self.tau if not self.is_single_dose else 10 * self.tau
        solution = root_scalar(objective_function,
                               args=(alpha, beta, self.absorption_rate_constant, alpha_term, beta_term,
                                     absorption_term),
                               method='toms748', bracket=[0, upper_bound_tmax], x0=self.tau / 5)

        if not solution.converged:
            self.add_comment('tmax not converged')

        return solution.root

    def _calculate_auc_tau_two_compartment(self, coefficient_a: float, coefficient_b: float,
                                           alpha: float, beta: float) -> float:
        """Calculate AUC over dosing interval for two-compartment model.
        
        For single dose, integrates the bi-exponential equation over [0, τ].
        For steady state, uses simplified steady-state expression.
        
        Args:
            coefficient_a: Pre-exponential coefficient A
            coefficient_b: Pre-exponential coefficient B
            alpha: Fast distribution/elimination rate constant (1/hr)
            beta: Slow distribution/elimination rate constant (1/hr)
            
        Returns:
            Area under the concentration-time curve over dosing interval (μM·hr)
            for unit dose
        """

        def auc_helper(coefficient, rate_constant):
            return coefficient / rate_constant * (1 - np.exp(-rate_constant * self.tau))

        if self.is_single_dose:
            return (auc_helper(coefficient_a, alpha) +
                    auc_helper(coefficient_b, beta) -
                    auc_helper(coefficient_a + coefficient_b, self.absorption_rate_constant))

        return (coefficient_a / alpha +
                coefficient_b / beta -
                (coefficient_a + coefficient_b) / self.absorption_rate_constant)

    def _calculate_accumulation_ratio(self, rate_constant: float) -> float:
        """Calculate steady-state accumulation ratio.
        
        Rss = 1 / (1 - exp(-k × τ))
        
        This ratio accounts for drug accumulation at steady state when
        dosing interval is shorter than time required for complete elimination.
        
        Args:
            rate_constant: Rate constant (1/hr) - can be ke, ka, alpha, or beta
            
        Returns:
            Accumulation ratio (dimensionless, ≥1.0)
        """
        return 1 / (1 - np.exp(-rate_constant * self.tau))

    def _calculate_coefficient_a_one_compartment(self) -> float:
        """Calculate pre-exponential coefficient A for one-compartment model.
        
        A = (F × Dose / V1) × ka / (ka - ke)
        
        This coefficient determines the magnitude of the absorption and
        elimination exponential terms.
        
        Returns:
            Coefficient A (μM) for unit dose, or NaN if calculation fails
        """
        if self.human_v1_L == 0:
            self.add_comment("ERROR: zero value found for V1")
            return np.nan
        if self.absorption_rate_constant - self.elimination_rate_constant == 0:
            self.add_comment("ERROR: (ka - ke) == 0")
            return np.nan

        dose_term = self.bioavailability * unit_dose / self.human_v1_L
        rate_term = self.absorption_rate_constant / (self.absorption_rate_constant - self.elimination_rate_constant)
        return dose_term * rate_term

    def _calculate_coefficient_a_two_compartment(self, alpha: float, beta: float, k21: float) -> float:
        """Calculate pre-exponential coefficient A for two-compartment model.
        
        A = (F × Dose / V1) × [(α - k21) / (α - β)] × [ka / (ka - α)]
        
        This coefficient weights the fast exponential term in the bi-exponential
        concentration-time profile.
        
        Args:
            alpha: Fast distribution/elimination rate constant (1/hr)
            beta: Slow distribution/elimination rate constant (1/hr)
            k21: Rate constant for return from peripheral to central compartment (1/hr)
            
        Returns:
            Coefficient A (μM) for unit dose, or NaN if calculation fails
        """
        if self.human_v1_L == 0:
            self.add_comment("ERROR: zero value found for V1")
            return np.nan
        if alpha - beta == 0:
            self.add_comment("ERROR: zero value found for (alpha - beta)")
            return np.nan
        if self.absorption_rate_constant - alpha == 0:
            self.add_comment("ERROR: zero value found for (ka - alpha)")
            return np.nan

        dose_term = self.bioavailability * unit_dose / self.human_v1_L
        alpha_term = (alpha - k21) / (alpha - beta)
        absorption_term = self.absorption_rate_constant / (self.absorption_rate_constant - alpha)
        return dose_term * alpha_term * absorption_term

    def _calculate_coefficient_b(self, alpha: float, beta: float, k21: float) -> float:
        """Calculate pre-exponential coefficient B for two-compartment model.
        
        B = (F × Dose / V1) × [(k21 - β) / (α - β)] × [ka / (ka - β)]
        
        This coefficient weights the slow exponential term in the bi-exponential
        concentration-time profile.
        
        Args:
            alpha: Fast distribution/elimination rate constant (1/hr)
            beta: Slow distribution/elimination rate constant (1/hr)
            k21: Rate constant for return from peripheral to central compartment (1/hr)
            
        Returns:
            Coefficient B (μM) for unit dose, or NaN if calculation fails
        """
        if self.human_v1_L == 0:
            self.add_comment("ERROR: zero value found for V1")
            return np.nan
        if alpha - beta == 0:
            self.add_comment("ERROR: zero value found for (alpha - beta)")
            return np.nan
        if self.absorption_rate_constant - beta == 0:
            self.add_comment("ERROR: zero value found for (ka - beta)")
            return np.nan

        dose_term = self.bioavailability * unit_dose / self.human_v1_L
        beta_term = (k21 - beta) / (alpha - beta)
        absorption_term = self.absorption_rate_constant / (self.absorption_rate_constant - beta)
        return dose_term * beta_term * absorption_term

    @staticmethod
    def _calculate_alpha(k10: float, k12: float, k21: float) -> float:
        """Calculate alpha rate constant for two-compartment model.
        
        Alpha is the fast rate constant from the bi-exponential equation:
        α = 0.5 × [(k10 + k12 + k21) + √((k10 + k12 + k21)² - 4 × k10 × k21)]
        
        Args:
            k10: Elimination rate constant from central compartment (1/hr)
            k12: Distribution rate constant from central to peripheral (1/hr)
            k21: Distribution rate constant from peripheral to central (1/hr)
            
        Returns:
            Fast distribution/elimination rate constant alpha (1/hr)
        """
        sum_k = k10 + k12 + k21
        discriminant = sum_k ** 2 - 4 * k10 * k21
        return 0.5 * (sum_k + math.sqrt(discriminant))

    @staticmethod
    def _calculate_beta(k10: float, k12: float, k21: float) -> float:
        """Calculate beta rate constant for two-compartment model.
        
        Beta is the slow rate constant from the bi-exponential equation:
        β = 0.5 × [(k10 + k12 + k21) - √((k10 + k12 + k21)² - 4 × k10 × k21)]
        
        Args:
            k10: Elimination rate constant from central compartment (1/hr)
            k12: Distribution rate constant from central to peripheral (1/hr)
            k21: Distribution rate constant from peripheral to central (1/hr)
            
        Returns:
            Slow distribution/elimination rate constant beta (1/hr)
        """
        sum_k = k10 + k12 + k21
        discriminant = sum_k ** 2 - 4 * k10 * k21
        return 0.5 * (sum_k - math.sqrt(discriminant))

    def _calculate_auc_infinity(self) -> float:
        """Calculate AUC to infinity for single dose scenarios.
        
        Returns:
            AUC from time zero to infinity in μM·hr, or NaN for multiple doses.
        """
        if self.human_cl_L_per_hr == 0:
            self.add_comment("ERROR: zero value found for cl")
            return np.nan
        if self.is_single_dose:
            return unit_dose * self.bioavailability / self.human_cl_L_per_hr
        return np.nan

    def _calculate_elimination_rate_constant(self) -> float:
        """Calculate first-order elimination rate constant from central compartment.
        
        k10 = CL / V1
        
        Also known as ke in one-compartment models.
        
        Returns:
            Elimination rate constant k10 (1/hr), or NaN if V1 is zero
        """
        if self.human_v1_L == 0:
            self.add_comment("ERROR: zero value found for V1")
            return np.nan
        return self.human_cl_L_per_hr / self.human_v1_L

    def _calculate_k12(self) -> float:
        """Calculate distribution rate constant from central to peripheral compartment.
        
        k12 = CL2 / V1
        
        Returns:
            Rate constant k12 (1/hr), or NaN if V1 is zero
        """
        if self.human_v1_L == 0:
            self.add_comment("ERROR: zero value found for V1")
            return np.nan
        return self.human_cl2_L_per_hr / self.human_v1_L

    def _calculate_k21(self) -> float:
        """Calculate distribution rate constant from peripheral to central compartment.
        
        k21 = CL2 / V2
        
        Returns:
            Rate constant k21 (1/hr), or NaN if V2 is zero
        """
        if self.human_v2_L == 0:
            return np.nan
        return self.human_cl2_L_per_hr / self.human_v2_L

    def _is_valid_value(self, value) -> bool:
        """Check if a value is valid and not NaN.
        
        Args:
            value: Value to check
            
        Returns:
            False if value is a float NaN, True otherwise
        """
        return not (isinstance(value, float) and np.isnan(value))

    def _scale_volume_from_animal(self, animal_volume_L_per_kg: float) -> float:
        """Scale animal volume of distribution to human using fraction unbound.
        
        Scaling approach:
        1. Calculate unbound volume in animal: Vd,u,animal = Vd,animal / fu,animal
        2. Apply to human with human protein binding: Vd,human = Vd,u,animal × fu,human
        
        This method assumes unbound volume is conserved across species.
        
        Args:
            animal_volume_L_per_kg: Animal volume of distribution (L/kg)
            
        Returns:
            Human volume of distribution (L/kg), or NaN if calculation fails
        """
        if not self._is_valid_value(animal_volume_L_per_kg):
            return np.nan
        if self.animal_fraction_unbound == 0:
            self.add_comment("ERROR: fup can't be zero")
            return np.nan

        unbound_volume = animal_volume_L_per_kg / self.animal_fraction_unbound
        human_volume_L = unbound_volume * self.human_fraction_unbound * HUMAN_BW
        return human_volume_L / HUMAN_BW

    def _scale_clearance_from_animal(self, animal_clearance_L_per_hr_per_kg: float) -> float:
        """Scale animal clearance to human using allometric scaling with SSA.
        
        Scaling approach:
        1. Calculate unbound clearance: CLu,animal = CL,animal / fu,animal
        2. Apply single-species allometry: CLu,scaled = CLu,animal × SSA
        3. Apply human protein binding: CL,human = CLu,scaled × fu,human
        
        Single-species allometry (SSA) is empirically derived for each species
        pair and accounts for differences in metabolic rate.
        
        Args:
            animal_clearance_L_per_hr_per_kg: Animal clearance (L/hr/kg)
            
        Returns:
            Human clearance (L/hr/kg), or NaN if calculation fails
        """
        if not self._is_valid_value(animal_clearance_L_per_hr_per_kg):
            return np.nan
        if self.animal_fraction_unbound == 0:
            self.add_comment("ERROR: fup can't be zero")
            return np.nan

        unbound_clearance = animal_clearance_L_per_hr_per_kg / self.animal_fraction_unbound
        scaled_clearance = unbound_clearance * self.animal_single_species_allometry
        human_clearance_L_per_hr = scaled_clearance * self.human_fraction_unbound * HUMAN_BW
        return human_clearance_L_per_hr / HUMAN_BW

    def _scale_intercompartmental_clearance_from_animal(self, animal_cl2_L_per_hr_per_kg: float) -> float:
        """Scale animal intercompartmental clearance to human.
        
        Scaling approach:
        1. Convert to absolute clearance: CL2,animal = CL2/kg × BW
        2. Calculate unbound clearance: CL2u,animal = CL2,animal / fu,animal
        3. Apply body weight allometry: CL2u,human = CL2u,animal × (BWhuman / BWanimal)^0.75
        4. Apply human protein binding: CL2,human = CL2u,human × fu,human
        5. Normalize by body weight: CL2,human/kg = CL2,human / BWhuman
        
        Args:
            animal_cl2_L_per_hr_per_kg: Animal intercompartmental clearance (L/hr/kg)
            
        Returns:
            Human intercompartmental clearance (L/hr/kg), or NaN if calculation fails
        """
        if not self._is_valid_value(animal_cl2_L_per_hr_per_kg):
            return np.nan
        if self.animal_fraction_unbound == 0 or self.animal_body_weight == 0:
            self.add_comment("ERROR: fup can't be zero")
            return np.nan

        animal_cl2_L_per_hr = animal_cl2_L_per_hr_per_kg * self.animal_body_weight
        unbound_clearance = animal_cl2_L_per_hr / self.animal_fraction_unbound
        allometric_scaling = (HUMAN_BW / self.animal_body_weight) ** 0.75
        human_cl2_L_per_hr = unbound_clearance * allometric_scaling * self.human_fraction_unbound
        return human_cl2_L_per_hr / HUMAN_BW
