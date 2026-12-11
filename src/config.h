#pragma once

#include <vector>
#include <unistd.h>
#include <sstream>
#include <fstream>
#include <iostream>
#include <cmath>

#include "types.h"

struct config_t
{
	std::string initial_state_path;
	std::string identifier;
	std::string output_folder;
	std::string checkpoints;
	double checkpoint_interval = -1;
	double max_timestep = -1;
	activ_t default_mobility = 0.002, transitioned_mobility = 0.04;
	double transition_interval = 0;
	size_t transition_count = 0;
	double scale_multiplier = 1;
	double propagation_chance = 0.95;
	bool use_potential_energy = false;
	int const_grain_count = 0;
	bool log_transitions = true;
	double propagation_ratio = 0;
	bool generate_analysis_files = true;
	// Z axis for the transition, by default it's 0
	int z_propagation_plane = 0; 

	// increase in transition time count in interval
	size_t transition_time_count_increase = 0;
	// switch to turn rampup on or off
	bool ramp_up_enabled = false;
	// high nucleation rate limit
	double high_nucleation_rate_limit = 0;

	// temperature based nucleation
	bool temp_ramp_enabled = false;
	double baseline_temperature = 0;      // T1 in Kelvin
	double baseline_low_nucleation = 0; // r1
	double activation_energy = 0;         // Ea
	double max_temperature = 0;           // Kelvin, 0 = no hold
	double heating_rate = 0;   // heating rate 
	// Half-width of the z-range for transitions
	int z_prop_tolerance = 1;

	// switch for stop on periodic boundary
	bool stop_on_periodic_cross = false;

	// default sweeping mechanism selection
	sweep_selection_t sweep_selection = SWEEP_SMALLEST;

	// Gaussian distribution of mobility 
	bool use_gaussian_mobility = false;
	double mobility_mean = 0.01;
	double mobility_std = 0.001;
	double mobility_delta = 0.99; // Delta M for untransitioned to transitioned
	double mobility_max = 1;
	double mobility_factor_min = 0.1;

	void checkpoints_to_vector(std::vector<double> *checkpoint_vector)
	{
		std::istringstream ss(checkpoints);
		std::string word;
		while (ss >> word)
		{
			checkpoint_vector->push_back(std::stoul(word));
		}
	}
	// Modify for slurm batch process with input and output override
	void load_config(const std::string &config_path, 
		const std::string &initial_state_override, 
		const std::string &output_override,
		int transition_count_override)
	{
		//std::ifstream cfgfile("grainsim_config.txt");
		std::ifstream cfgfile(config_path);
		if (!cfgfile) {
			std::cerr << "Error: could not open config file \"" << config_path << "\"\n";
			std::exit(1);
		}
		
		std::string line;
		while (std::getline(cfgfile, line))
		{
			std::istringstream ss(line);
			std::string key, equals, value, tempv;

			if(!(ss >> key)) continue;
			if (key[0] == '#') continue;

			if (!(ss >> equals)) continue;
			if (!(ss >> value)) continue;
			while (ss >> tempv)
			{
				value.append(" ");
				value.append(tempv);
			}

			if (key == "INITIAL_STATE_FILE")
			{
				initial_state_path = value;
			}
			else if (key == "OUTPUT_FOLDER")
			{
				output_folder = value;
			}
			else if (key == "IDENTIFIER")
			{
				identifier = value;
			}
			else if (key == "CHECKPOINTS")
			{
				checkpoints = value;
			}
			else if (key == "PERIODIC_CHECKPOINT_INTERVAL")
			{
				checkpoint_interval = std::stod(value);
			}
			else if (key == "MAX_TIMESTEP")
			{
				max_timestep = std::stod(value);
			}
			else if (key == "DEFAULT_MOBILITY")
			{
				default_mobility = std::stod(value);
			}
			else if (key == "TRANSITIONED_MOBILITY")
			{
				transitioned_mobility = std::stod(value);
			}
			else if (key == "TRANSITION_INTERVAL")
			{
				transition_interval = std::stod(value);
			}
			else if (key == "TRANSITION_COUNT")
			{
				transition_count = std::stoi(value);
			}
			else if (key == "PROPAGATION_CHANCE")
			{
				propagation_chance = std::stod(value);
			}
			else if (key == "USE_POTENTIAL_ENERGY")
			{
				use_potential_energy = value == "true";
			}
			else if (key == "SCALE_MULTIPLIER")
			{
				scale_multiplier = std::stod(value);
			}
			else if (key == "LOG_BOUNDARY_TRANSITIONS")
			{
				log_transitions = value == "true";
			}
			else if (key == "CONST_GRAIN_COUNT")
			{
				const_grain_count = std::stoi(value);
			}
			else if (key == "PROPAGATION_RATIO")
			{
				propagation_ratio = std::stod(value);
			}
			else if (key == "GENERATE_ANALYSIS_FILES")
			{
				generate_analysis_files = value == "true";
			}
			// add config: z axis
			else if (key == "Z_PROP_PLANE"){
				z_propagation_plane = std::stoi(value);
				//std::cout << "[INFO] Z_PROP_PLANE: " << z_propagation_plane << std::endl;
			}
			else if (key == "TRANSITION_TIME_COUNT_INCREASE")
			{
				transition_time_count_increase = std::stoul(value);
			}
			else if (key == "RAMP_UP_ENABLED")
			{
				ramp_up_enabled = value == "true";
			}
			else if (key == "HIGH_NUCLEATION_RATE_LIMIT")
			{
				high_nucleation_rate_limit = std::stod(value);
			}
			else if (key == "Z_PROP_TOLERANCE")
			{
				z_prop_tolerance = std::stod(value);
				//std::cout << "[INFO] Z_PROP_TOLERANCE: " << z_prop_tolerance << std::endl;
			}
			else if (key == "STOP_ON_PERIODIC_CROSS")
			{
				stop_on_periodic_cross = value == "true";
			}
			else if (key == "SWEEP_SELECTION")
			{
				if (value == "smallest") sweep_selection = SWEEP_SMALLEST;
				else if (value == "largest")  sweep_selection = SWEEP_LARGEST;
				else if (value == "random")   sweep_selection = SWEEP_RANDOM;
			}
			// add-ons for temperature
			else if (key == "TEMP_RAMP_ENABLED")
			{
				temp_ramp_enabled = value == "true";
			}
			else if (key == "BASELINE_TEMPERATURE")
			{
				baseline_temperature = std::stod(value);
			}
			else if (key == "BASELINE_LOW_NUCLEATION")
			{
				baseline_low_nucleation = std::stod(value);
			}
			else if (key == "ACTIVATION_ENERGY")
			{
				activation_energy = std::stod(value);
			}
			else if (key == "MAX_TEMPERATURE")
			{
				max_temperature = std::stod(value);
			}
			else if (key == "HEATING_RATE")
			{
				heating_rate = std::stod(value);
			}
			// add-ons for Gaussian mobility
			else if (key == "USE_GAUSSIAN_MOBILITY")
			{
				use_gaussian_mobility = value == "true";
			}
			else if (key == "MOBILITY_MEAN")
			{
				mobility_mean = std::stod(value);
			}
			else if (key == "MOBILITY_STD")
			{
				mobility_std = std::stod(value);
			}
			else if (key == "MOBILITY_DELTA")
			{
				mobility_delta = std::stod(value);
			}
			else if (key == "MOBILITY_MAX")
			{
				mobility_max = std::stod(value);
			}
			else if (key == "MOBILITY_FACTOR_MIN")
			{
				mobility_factor_min = std::stod(value);
			}
			else
			{
				std::cout << "Warning: Unknown config key \"" << key << "\"." << std::endl;
			}
		}

		// Override with function config
		if (!initial_state_override.empty()) {
			initial_state_path = initial_state_override;
		}
		if (!output_override.empty()) {
			output_folder = output_override;
		}
		// overrite transition count
		// if (transition_count_override>= 0) {
		// 	transition_count = transition_count_override;
		// }
		// override transition count
		if (transition_count_override >= 0) {
			if (temp_ramp_enabled) {
				baseline_low_nucleation = transition_count_override;
				std::cout << "[INFO] --transition-count overrides baseline_low_nucleation in temperature mode" << std::endl;
			} else {
				transition_count = transition_count_override;
			}
		}
		// check temperature based nucleation settings
		if (temp_ramp_enabled) {
			if (ramp_up_enabled) {
				std::cerr << "Error: TEMP_RAMP_ENABLED and RAMP_UP_ENABLED both drive the count; enable only one.\n";
				std::exit(1);
			}
			if (baseline_temperature <= 0 || baseline_low_nucleation <= 0 || activation_energy <= 0) {
				std::cerr << "Error: TEMP_RAMP_ENABLED needs positive BASELINE_TEMPERATURE, baseline_low_nucleation and ACTIVATION_ENERGY.\n";
				std::exit(1);
			}
			if (max_temperature != 0 && max_temperature < baseline_temperature) {
				std::cerr << "Error: MAX_TEMPERATURE must be 0 (no hold) or >= BASELINE_TEMPERATURE.\n";
				std::exit(1);
			}
		}

		// check Gaussian mobility settings
		if (use_gaussian_mobility) {
			if (!std::isfinite(mobility_mean) || mobility_mean <= 0) {
				std::cerr << "Error: MOBILITY_MEAN must be a finite number greater than 0.\n";
				std::exit(1);
			}
			if (!std::isfinite(mobility_std) || mobility_std < 0) {
				std::cerr << "Error: MOBILITY_STD must be a finite number, 0 or positive.\n";
				std::exit(1);
			}
			if (!std::isfinite(mobility_delta)) {
				std::cerr << "Error: MOBILITY_DELTA must be a finite number.\n";
				std::exit(1);
			}
			if (!std::isfinite(mobility_max) || mobility_max <= 0) {
				std::cerr << "Error: MOBILITY_MAX must be a finite number greater than 0.\n";
				std::exit(1);
			}
			if (!std::isfinite(mobility_factor_min) || mobility_factor_min <= 0 || mobility_factor_min > 1) {
				std::cerr << "Error: MOBILITY_FACTOR_MIN must be greater than 0 and at most 1.\n";
				std::exit(1);
			}
			// lowest transitioned value: the lowest draw plus Delta M
			if (mobility_mean * mobility_factor_min + mobility_delta <= 0) {
				std::cerr << "Error: MOBILITY_DELTA is too far below 0; a transitioned boundary could get a mobility of 0 or less.\n";
				std::exit(1);
			}
		}

		// make sure ends with slash
		if (!output_folder.empty()) {
			char last = output_folder.back();
			if (last != '/' && last != '\\'){
				output_folder.push_back('/');
			}
		}
	}

	// print config info
	void print() const
	{
		std::cout << "[INFO] ===== Config =====" << std::endl;
		std::cout << "[INFO] DEFAULT_MOBILITY             = " << default_mobility << std::endl;
		std::cout << "[INFO] TRANSITIONED_MOBILITY        = " << transitioned_mobility << std::endl;
		std::cout << "[INFO] TRANSITION_INTERVAL          = " << transition_interval << std::endl;
		std::cout << "[INFO] TRANSITION_COUNT             = " << transition_count << std::endl;
		std::cout << "[INFO] PROPAGATION_CHANCE           = " << propagation_chance << std::endl;
		std::cout << "[INFO] PROPAGATION_RATIO            = " << propagation_ratio << std::endl;
		std::cout << "[INFO] USE_POTENTIAL_ENERGY         = " << (use_potential_energy ? "true" : "false") << std::endl;
		std::cout << "[INFO] SWEEP_SELECTION              = " << (sweep_selection == SWEEP_SMALLEST ? "smallest"
			: sweep_selection == SWEEP_LARGEST  ? "largest" : "random") << std::endl;
		std::cout << "[INFO] Z_PROP_PLANE                 = " << z_propagation_plane << std::endl;
		std::cout << "[INFO] Z_PROP_TOLERANCE             = " << z_prop_tolerance << std::endl;
		std::cout << "[INFO] RAMP_UP_ENABLED              = " << (ramp_up_enabled ? "true" : "false") << std::endl;
		std::cout << "[INFO] TRANSITION_TIME_COUNT_INCREASE = " << transition_time_count_increase << std::endl;
		std::cout << "[INFO] HIGH_NUCLEATION_RATE_LIMIT   = " << high_nucleation_rate_limit << std::endl;
		// add on fir temeprature settings 
		std::cout << "[INFO] TEMP_RAMP_ENABLED            = " << (temp_ramp_enabled ? "true" : "false") << std::endl;
		std::cout << "[INFO] BASELINE_TEMPERATURE         = " << baseline_temperature << std::endl;
		std::cout << "[INFO] BASELINE_LOW_NUCLEATION    = " << baseline_low_nucleation << std::endl;
		std::cout << "[INFO] ACTIVATION_ENERGY            = " << activation_energy << std::endl;
		std::cout << "[INFO] MAX_TEMPERATURE              = " << max_temperature << std::endl;
		std::cout << "[INFO] HEATING_RATE                 = " << heating_rate << std::endl;
		std::cout << "[INFO] STOP_ON_PERIODIC_CROSS        = " <<  (stop_on_periodic_cross ? "true" : "false") <<std::endl;
		// print config for gaussian mobility 
		std::cout << "[INFO] USE_GAUSSIAN_MOBILITY        = " << (use_gaussian_mobility ? "true" : "false") << std::endl;
		std::cout << "[INFO] MOBILITY_MEAN                = " << mobility_mean << std::endl;
		std::cout << "[INFO] MOBILITY_STD                 = " << mobility_std << std::endl;
		std::cout << "[INFO] MOBILITY_DELTA               = " << mobility_delta << std::endl;
		std::cout << "[INFO] MOBILITY_MAX                 = " << mobility_max << std::endl;
		std::cout << "[INFO] MOBILITY_FACTOR_MIN          = " << mobility_factor_min << std::endl;
		std::cout << "[INFO] Build: " << __DATE__ << " " << __TIME__ << std::endl;
		std::cout << "[INFO] ==================" << std::endl;
	}
};