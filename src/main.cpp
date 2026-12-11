// (c) 2023 Benjamin Zalatan Productions
// Extended and modified by Surui Huang, 2025
// Keep circulating the tapes

#include <iostream>
#include <vector>
#include <sstream>
#include <iomanip>
#include <algorithm>
#include <zip.h>
#include <fstream>

#include "vtk.h"
#include "lattice.h"
#include "octree3.h"
#include "debug_timer.h"
#include "config.h"
#include "analysis.h"
#include "zip_utils.h"
#include "array3d.h"
#include "nucleation.h"


// cd C:\Stuff\School\summer 2023\grainsim
// g++ -O3 CPPGrainSim/main.cpp -o grainsim.out -static
void print_usage()
{
    std::cerr << "Usage:\n"
			<< "  grainsim [--config <file>] [--initial <seed.ph>] [--output <folder>]\n\n"
			<< "Options:\n"
			<< "  --config <file>    Path to config file (default: grainsim_config.txt)\n"
			<< "  --initial <path>   Override INITIAL_STATE_FILE from config\n"
			<< "  --output <path>    Override OUTPUT_FOLDER from config\n"
			<< "  --format <fmt>   vtk (default) | mat | npy\n"
			<< std::endl;
}


int main(int argc, char *argv[])
{
	// add on for params config 
	std::string config_path = "grainsim_config.txt";
	std::string init_override;
	std::string out_override;
	std::string output_format = "vtk";
	bool debug_enabled = false;

	int transition_override = -1;   // -1 = don't override

	for(int i = 1; i < argc; ++i) {
		std::string arg = argv[i];
		// config file path
		if (arg == "--config" && i+1 < argc) {
			config_path = argv[++i];
		}
		else if (arg == "--initial" && i+1 < argc) {
			init_override = argv[++i];
		}
		else if (arg == "--output" && i+1 < argc) {
			out_override = argv[++i];
		}
		// override with transition count
		else if (arg == "--transition-count" && i+1 < argc) {
			transition_override = std::atoi(argv[++i]);
		}
		// override for mat format
		else if (arg == "--format" && i+1 < argc) { output_format = argv[++i]; }
		else if (arg == "--debug") {debug_enabled = true;}
		else {
			std::cerr << "Unknown or incomplete argument: " << arg << "\n\n";
			print_usage();
			std::exit(1);
		}
	}
	// Load the config file.
	config_t cfg;
	std::cout << "Loading: " << cfg.initial_state_path << std::endl;
	cfg.load_config(config_path, init_override, out_override, transition_override);
	cfg.print();
	std::cout << "[INFO] debug = " << (debug_enabled ? "on" : "off") << std::endl;

	// Create the lattice from file.
	lattice_t *cube;

	// If the scale multiplier is not 1, scale the lattice.
	if (cfg.scale_multiplier != 1)
	{
		lattice_t *temp = vtk::from_file(cfg.initial_state_path.c_str(), false);
		cube = vtk::scale_lattice(temp, cfg.scale_multiplier, false);
		delete temp;
	}
	else
	{
		cube = vtk::from_file(cfg.initial_state_path.c_str(), false);
	}

	lattice_analyzer_t analyze;

	cube->default_mobility = cfg.default_mobility;
	cube->transitioned_mobility = cfg.transitioned_mobility;
	cube->grain_count = cfg.const_grain_count;
	cube->z_propagation_plane = cfg.z_propagation_plane;
	cube->z_tolerance = cfg.z_prop_tolerance;	// for boundary range
	cube->debug_enabled = debug_enabled;
	cube->sweep_selection = cfg.sweep_selection;
	cube->boundary_tracker.track_area_changes = cfg.use_potential_energy;	// update for sweep

	// assign mobility for boundaries
	if (cfg.use_gaussian_mobility)
	{
		// default mobility: mean, transitioned mobility: mean + delta m
		cube->default_mobility = cfg.mobility_mean;
		cube->transitioned_mobility = cfg.mobility_mean + cfg.mobility_delta;
		cube->boundary_tracker.use_gaussian_mobility = true;
		cube->boundary_tracker.mobility_sigma = cfg.mobility_std / cfg.mobility_mean;	// convert absolute mobility std to relative std.
		cube->boundary_tracker.mobility_factor_min = cfg.mobility_factor_min;
		cube->boundary_tracker.mobility_max = cfg.mobility_max;
		cube->boundary_tracker.mobility_delta = cfg.mobility_delta;
	}
	cube->init();
	
	// print the mobility distribution of the boundaries init() found
	if (cfg.use_gaussian_mobility) cube->boundary_tracker.print_mobility_factors(cube->default_mobility, cube->transitioned_mobility);

	//  the smallest grain dimension (so 256x256x512 would have a diameter of 256 voxels).
	const coord_t min_side = std::min({cube->side_length_x,
	                                   cube->side_length_y,
	                                   cube->side_length_z});
	bool cross_periodic = false;

	// Generate the checkpoint list.
	std::vector<double> checkpoints;
	if (!cfg.checkpoints.empty())
	{
		cfg.checkpoints_to_vector(&checkpoints);
	}
	unsigned char curr_checkpoint = 0;

	// Start global timer.
	debug_timer_t timer;
	timer.start();

	double timestep = 0, curr_step, log_duration = 0, transition_duration = 0, next_checkpoint = cfg.checkpoint_interval;
	int vtkcount = 0;

	if (cfg.log_transitions) cube->begin_logging_transitions(cfg.output_folder);

	// initialize transition_interval as the config file
	double ramp_up_transition_count  = 0;
	// for temperature based nucleation rate
	double estimated_temperature = cfg.temp_ramp_enabled ? cfg.baseline_temperature : 0;
	std::ofstream temperature_log;
	if (cfg.temp_ramp_enabled)
	{
		temperature_log.open(cfg.output_folder + "temperature.txt");
		temperature_log << "timestep\ttarget_T\traw_count\tused_count\tT_est\n";

	}
	double next_transition_time = cfg.transition_interval;

	// create small zips for every batch size
	std::vector<std::string> small_zips;


	//count for max temperature
	// double max_temperature_count = 0; // 0 = no temperature cap
	// if (cfg.temp_ramp_enabled && cfg.max_temperature > 0)
	// {
	// 	max_temperature_count = std::floor(nucleation::rate_from_temperature(cfg.max_temperature, cfg.baseline_low_nucleation, cfg.baseline_temperature, cfg.activation_energy));
	// 	if (max_temperature_count < 1)
	// 	{
	// 		std::cerr << "Error: MAX_TEMPERATURE " << cfg.max_temperature << " K allows fewer than one transition per interval.\n";
	// 		std::exit(1);
	// 	}
	// 	std::cout << "[INFO] MAX_TEMPERATURE " << cfg.max_temperature << " K caps the count at " << max_temperature_count << " per interval" << std::endl;
	// }

	// Main simulation loop.
	while (true)
	{
		// Flip a voxel and store elapsed timesteps.
		curr_step = cube->step();
		// Debug condition for halting
		// activity sum drifts to zero or negative so log duration never reaches
		if (!std::isfinite(curr_step) || curr_step < 0) {
			std::cerr << "DEBUG: step() returned dT=" << curr_step
					<< " at T=" << timestep
					<< ", A=" << cube->system_activity()
					<< ", flips=" << cube->total_flips << std::endl;
			break;
		}

		static double last = -1.0;
		if (ramp_up_transition_count != last) {
			//std::cout << "t=" << timestep << " ramp=" << ramp_up_transition_count << "\n";
			last = ramp_up_transition_count;
		}

		// Update current timestep.
		timestep += curr_step;
		log_duration += curr_step;
		transition_duration += curr_step;
		if (cfg.use_potential_energy)
		{
			if (cfg.log_transitions) cube->set_log_timestep(timestep);
			cube->sweep_changed_boundaries();
		}

		// clean up vanished boundaries during the flip
		if (!cube->boundary_tracker.empty_boundaries.empty())
		{
			cube->boundary_tracker.remove_empty_boundaries();
		}


		// DEBUG: loop spinning but timestep frozen
		static uint64_t iters = 0;
		static double t_mark = 0.0;
		if (++iters % 100000000ULL == 0)
		{
			if (timestep <= t_mark) 
			{
				std::cerr << "DEBUG: no timestep progress over 1e8 iterations"
				          << " (T=" << timestep
				          << ", A=" << cube->system_activity()
				          << ", flips=" << cube->total_flips << ")" << std::endl;
				break;
			}
			t_mark = timestep;
		}

		// updates for ramp-up nucleaton rate
		if (cfg.ramp_up_enabled) {
			// NucleationRate(t) = Constant * MCS, capped at limit, discrete
			if (timestep >= next_transition_time) {
				ramp_up_transition_count = std::min(
					cfg.high_nucleation_rate_limit, 
					ramp_up_transition_count + cfg.transition_time_count_increase
				);
				std::cout << "Ramp up nucleation rate increased to: " << ramp_up_transition_count << std::endl;

				next_transition_time += cfg.transition_interval;
			}
		} 
		// discrete ramp up 		
		else if (!cfg.temp_ramp_enabled) {
			ramp_up_transition_count = cfg.transition_count;
		}

		// Debug logging.
		if (log_duration >= 20000)
		{
			//std::cout << "T = " << timestep << ", dT = " << curr_step << ", A = " << cube->system_activity() << ", Flips = " << cube->total_flips << ", tFlips = " << cube->transformed_flips << ", dTime = " << timer.lap() << " sec, tTime = " << timer.total() << " sec" << std::endl;
			std::cout << "T = " << timestep << ", dT = " << curr_step << ", A = " << cube->system_activity() << ", Flips = " << cube->total_flips << ", tFlips = " << cube->transformed_flips << ", dTime = " << timer.lap() << " sec, tTime = " << timer.total() << " sec";
			if (cfg.temp_ramp_enabled) std::cout << ", T_est = " << estimated_temperature << " K";
			std::cout << std::endl;

			log_duration = 0;
		}

		// Transition some boundaries if applicable.
		if (transition_duration >= cfg.transition_interval)
		{
			// temperature ramp up
			if (cfg.temp_ramp_enabled)
			{
				// tmperature at timestep t: T(t) = T1 + hr times t
				double target_temperature = cfg.baseline_temperature + cfg.heating_rate * timestep;
				// cap to max temerature 
				if (cfg.max_temperature > 0 && target_temperature > cfg.max_temperature){
					target_temperature = cfg.max_temperature;
				}

				// count that temperature needs
				double raw_count = nucleation::rate_from_temperature(target_temperature, cfg.baseline_low_nucleation, cfg.baseline_temperature, cfg.activation_energy);
				// capped at high nucleation rate limit 
				double used_count = std::round(std::min(raw_count, cfg.high_nucleation_rate_limit));
				ramp_up_transition_count = used_count;

				// Temperature the rounded, capped count actually implies.
				estimated_temperature = nucleation::temperature_from_rate(used_count, cfg.baseline_low_nucleation, cfg.baseline_temperature, cfg.activation_energy);

				std::cout << "Temperature ramp: t = " << timestep << ", target T = " << target_temperature << " K"
				          << ", raw count = " << raw_count << ", used count = " << used_count << ", T_est = " << estimated_temperature << " K" << std::endl;
				if (temperature_log.is_open())
					temperature_log << timestep << '\t' << target_temperature << '\t' << raw_count << '\t' << used_count << '\t' << estimated_temperature << std::endl;
			}

			if (ramp_up_transition_count > 0)
			{
				std::cout << "Transition some boundaries if applicable." << std::endl;
				if (cfg.log_transitions) cube->set_log_timestep(timestep);
				//cube->transition_boundaries(ramp_up_transition_count, cfg.propagation_chance, cfg.propagation_ratio, cfg.use_potential_energy);
				cube->transition_boundaries(ramp_up_transition_count, cfg.propagation_chance, cfg.propagation_ratio);
			}
			transition_duration = 0;
		}


		//std::cout << "Current Timestep: " << timestep << std::endl;
		// Check if VTK should be generated.
		if (checkpoints.size() > 0 && curr_checkpoint < checkpoints.size() && timestep >= checkpoints[curr_checkpoint]) // The current timestep is an explicit checkpoint.
		{

			std::stringstream ss;
			ss << cfg.output_folder << cfg.identifier << "_" << std::setw(4) << std::setfill('0') << std::to_string(vtkcount + 1) << '_' << std::to_string((size_t)timestep);
			std::string base = ss.str();
			std::string out_path; 
			std::string cls_path;

			if (output_format == "vtk")
			// WRITE TO VTK 
			{			
				std::cout << "Check if VTK should be generated." << std::endl;
				//std::stringstream ss;
				//ss << cfg.output_folder << cfg.identifier << "_" << std::setw(4) << std::setfill('0') << std::to_string(vtkcount + 1) << '_' << std::to_string((size_t)timestep) << ".vtk";
				//std::string vtk_path = ss.str();
				out_path = base + ".vtk";
				vtk::to_vtk(out_path.c_str(), cube);
			}
			else{
				// WRITE TO MAT
				// array3d::cube3d_t vol = array3d::to_cube(cube);
				auto vol = array3d::to_cube(cube);
				out_path = base + "." + output_format;
				array3d::to_mat(out_path.c_str(), vol);

				// mobility
				auto cls = array3d::to_cube_mobility(cube);
				cls_path = base + "mobility." + output_format;
				array3d::to_mat(cls_path.c_str(), cls, "mobility");
			}

			// Log files 
			std::string json_path; // json path

			if (cfg.log_transitions) cube->flush_log_file();

			// write to analysis file
			if (cfg.generate_analysis_files)
			{
				std::cout << "Beginning analysis..." << std::endl;
				analyze.load_lattice(cube);
				ss.str(std::string());
				//ss << cfg.output_folder << cfg.identifier << "_" << std::setw(4) << std::setfill('0') << std::to_string(vtkcount + 1) << '_' << std::to_string((size_t)timestep) << "_analysis.txt";
				ss << cfg.output_folder << cfg.identifier << "_" << std::setw(4) << std::setfill('0') << std::to_string(vtkcount + 1) << '_' << std::to_string((size_t)timestep) << "_analysis.json";
				
				// josn file
				json_path = ss.str();
				analyze.save_analysis_to_json(ss.str().c_str(), timestep);
			}
			bundle_and_cleanup(out_path, json_path, cls_path);
			small_zips.push_back(out_path.substr(0, out_path.size() - 4) + ".zip");

			cross_periodic = cube->cross_periodic_boundary();
			++vtkcount;
			++curr_checkpoint;

			if (cfg.max_timestep <= 0 && curr_checkpoint >= checkpoints.size()) break;
		}
		else if (cfg.checkpoint_interval > 0 && timestep >= next_checkpoint)
		{
			// std::stringstream ss;
			// ss << cfg.output_folder << cfg.identifier << "_" << std::setw(4) << std::setfill('0') << std::to_string(vtkcount + 1) << '_' << std::to_string((size_t)timestep) << ".vtk";
			// std::string vtk_path = ss.str();
			// vtk::to_vtk(vtk_path.c_str(), cube);

			std::stringstream ss;
			ss << cfg.output_folder << cfg.identifier << "_" << std::setw(4) << std::setfill('0') << std::to_string(vtkcount + 1) << '_' << std::to_string((size_t)timestep);
			std::string base = ss.str();
			std::string out_path; 
			std::string cls_path;

			if (output_format == "vtk")
			// WRITE TO VTK 
			{			
				std::cout << "Check if VTK should be generated." << std::endl;
				//std::stringstream ss;
				//ss << cfg.output_folder << cfg.identifier << "_" << std::setw(4) << std::setfill('0') << std::to_string(vtkcount + 1) << '_' << std::to_string((size_t)timestep) << ".vtk";
				//std::string vtk_path = ss.str();
				out_path = base + ".vtk";
				vtk::to_vtk(out_path.c_str(), cube);
			}
			else{

				auto vol = array3d::to_cube(cube);
				out_path = base + "." + output_format;
				array3d::to_mat(out_path.c_str(), vol);

				// mobility
				auto cls = array3d::to_cube_mobility(cube);
				cls_path = base + "_mobility." + output_format;
				array3d::to_mat(cls_path.c_str(), cls, "mobility");
			}

			std::string json_path;
			if (cfg.log_transitions) cube->flush_log_file();

			if (cfg.generate_analysis_files)
			{
				//std::cout << "Grain count: " << analyze.get_grain_count() << std::endl;
				std::cout << "Beginning analysis..." << std::endl;
				analyze.load_lattice(cube);

				ss.str(std::string());
				ss << cfg.output_folder << cfg.identifier << "_" << std::setw(4) << std::setfill('0') << std::to_string(vtkcount + 1) << '_' << std::to_string((size_t)timestep) << "_analysis.json";
				
				json_path = ss.str();
				analyze.save_analysis_to_json(json_path.c_str(), timestep);

			}
			bundle_and_cleanup(out_path, json_path, cls_path);
			small_zips.push_back(out_path.substr(0, out_path.size() - 4) + ".zip");

			// check if cross periodic boundary
			cross_periodic = cube->cross_periodic_boundary();
			++vtkcount;
			next_checkpoint += cfg.checkpoint_interval;
		}

		// Break if the max timestep is reached.
		if (cfg.max_timestep > 0 && timestep >= cfg.max_timestep) {break;}

		if (cfg.stop_on_periodic_cross && cross_periodic){
			std::cout << "Crossed periodic boundary, stopping." << std::endl;
			break;
		}
		// break if grain size is less than 5
		if (cfg.generate_analysis_files && analyze.get_grain_count() > 0 && analyze.get_grain_count() <= 5)
		{
			std::cout << "Grain count reached " << analyze.get_grain_count() << ", stopping." << std::endl;
			break;
		}

		if (cfg.generate_analysis_files && analyze.get_max_rad() >= 0.5*min_side)
		{
			std::cout << "Max grain radius " << analyze.get_max_rad() << " >= " << 0.5 * min_side << ", stopping." << std::endl;
			break;
		}
	}

	if (cfg.log_transitions) cube->stop_logging_transitions();
	if (temperature_log.is_open()) temperature_log.close();

	// Merge all zips into one
	std::cout << "Small zips to merge: " << small_zips.size() << std::endl;
	for (const auto& z : small_zips){
		std::cout << "  " << z << " exists=" << std::filesystem::exists(z) << std::endl;
	}
	std::string final_zip = cfg.output_folder + cfg.identifier + "_all.zip";
	merge_zips(small_zips, final_zip);



	// Commented out code for octree testing

	/*lattice_t cube(1);
	size_t size = 100;
	unsigned char height = 6;
	voxel_t *vlist = new voxel_t[size * size * size];
	octree3_t tree(128, log2(128));
	for (size_t z = 0; z < size; ++z)
	{
		for (size_t y = 0; y < size; ++y)
			for (size_t x = 0; x < size; ++x) {
				tree.delta(x, y, z, 1);
				vlist[x + y * size + z * size * size].activity = 1;
			}
	}

	for (size_t i = 0; i < 10000; ++i)
	{
		coord_t x, y, z;
		x = cube.rng(0, size);
		y = cube.rng(0, size);
		z = cube.rng(0, size);

		std::cout << "=================" << std::endl;
		std::cout << "real: " << x << ", " << y << ", " << z << std::endl;

		tree.delta(x, y, z, 1);
		vlist[x + y * size + z * size * size].activity = 1;
		std::cout << "setting vindex " << x + y * size + z * size * size << " to 1 " << std::endl;

		coord_t vx, vy, vz;
		tree.get_voxel_from_sum_activity(&vx, &vy, &vz, 1, vlist, 100);

		std::cout << "pred: " << vx << ", " << vy << ", " << vz << std::endl;

		if (x != vx || y != vy || z != vz)
		{
			std::cout << "!!!!!!!!!!!!!!!!!!!!!!!!!! MISMATCH!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!" << std::endl;
		}

		tree.delta(x, y, z, -1);
		vlist[x + y * size + z * size * size].activity = 0;
	}*/

	//tree.dump();
	//tree.dump_level(height - 1);

	/*coord_t vx, vy, vz;
	tree.get_voxel_from_sum_activity(&vx, &vy, &vz, size * size * size / 2, vlist);
	std::cout << vx << ", " << vy << ", " << vz << std::endl;*/
}