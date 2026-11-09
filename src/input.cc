/// Loads up model fron the input ./bici file

#include <string>
#include <sstream>
#include <iostream>
#include <fstream>
#include <cmath> 
#include <algorithm> 
 
using namespace std;

#include "input.hh"
#include "output.hh"
#include "utils.hh"

/// Initialises the model 
Input::Input(Model &model, string file, unsigned int seed, Mpi &mpi, bool sup_) : model(model), mpi(mpi)
{
	sup = sup_;
	datadir = "";
	
	print_diag("start import");

	terminate = false;
	
	auto no_proc = model.no_process();
	
	input_file = file;
	
	if(!no_proc){
		percentage_start(LOAD_PER,sup);
	
		percentage(0,100,sup);
	}
	
	if(op()){
		ifstream fin(file);
		if(!fin) run_error("File '"+file+"' could not be loaded");
	
		do{
			string line;

			getline(fin,line);
		
			remove_cr(line);
		
			lines_raw.push_back(line);
			
			//remove_escape_char(line); This can't be done here because of encode
			//replace_tri_brac(line);
		
			lines.push_back(line);
			
			if(fin.eof()) break;
		}while(true);
	}
	
	print_diag("start process");
	
#ifdef USE_MPI 
	mpi.bcast(lines);
	mpi.bcast(lines_raw);
#endif

	switch(model.mode){
	case TORNADO_SETUP: case TORNADO_RESULT: case SCAN_SETUP: case SCAN_RESULT: emsg("SHould bot be mode"); break;
	case DATA_CLEAR: return;
	default: break;
	}

	auto command_line = extract_command_line(lines); // Converts from text lines to command lines

	load_data_files(command_line);

	if(model.mode == COMPRESS){ compress_command_lines(command_line,lines_raw,false); return;}
	
	if(model.mode == DECOMPRESS){ compress_command_lines(command_line,lines_raw,true); return;}
			
	remove_escape_command_line(command_line);
			
	if(model.mode == EXT) check_inference_done(command_line);
	
	// Import happens in seven stages:
	// (0) Determines if simulation, inference or post_sim
	// (1) Simulation or inference details
	// (2) Load species, classification and compartment information
	// (3) Load parameter information
	// (4) Load transitions
	// (5) Adds individuals to the system
	// (6) Everything else
	
	for(auto loop = 1u; loop <= 6; loop++){ 
		print_diag("loop="+to_string(loop));

		// Keeps track of the current species and classification 
		p_current = UNSET; cl_current = UNSET; 
	
		if(model.nspecies == 1){
			p_current = 0;
			if(model.species[p_current].ncla == 1) cl_current = 0;
		}
	
		// Determines if using simulation initial conditions
		auto use_sim_ic = false;
		switch(model.mode){
		case SIM: use_sim_ic = true; break;
		case PPC: if(model.details.param_only) use_sim_ic = true; break;
		case DATA_SIM: use_sim_ic = true; break;
		default: break;
		}
	
		auto num_sim = 0u, num_inf = 0u, num_ppc = 0u;
		
		for(const auto &line : command_line){
			line_num = line.line_num;
			auto cname = line.command;
		
			auto process = true;
			switch(loop){
			case 1:  // Gets simulation or inference details
				switch(cname){
				case SIMULATION: 
					if(model.mode != SIM && model.mode != DATA_SIM){
						process = false; 
					}
					else{
						num_sim++;
						if(num_sim > 1) alert_import("The 'simulation' command can only be specified once.");
					}
					break;
				
				case INFERENCE:
					if(model.mode != INF && model.mode != PPC && model.mode != EXT 
					 && model.mode != DATA_SHOW){
						process = false; 
					}
					else{
						num_inf++;
						if(num_inf > 1) alert_import("The 'inference' command can only be specified once.");
					}
					break;
					
				case POST_SIM:
					if(model.mode != PPC) process = false; 
					else{
						num_ppc++;
						if(num_ppc > 1) alert_import("The 'post-sim' command can only be specified once.");
					}
					break;
				
				case DATA_DIR: break;
				
				default: process = false; break;
				}
				break;
				
			case 2:   // In the first pass create species, classifications and compartments
				switch(cname){
				case SPECIES: case CLASS: case COMP: case COMP_ALL: case IND_EFFECT: 
				case DEFINE: break;
				default: process = false; break;
				}
				break;
				
			case 3:   // In the next pass the parameters 
				switch(cname){
				case PARAM: case DERIVED: break;
				default: process = false; break;
				}
				break;
			
			case 4:   // Transitions
				switch(cname){
				case SPECIES: case CLASS: case TRANS: case TRANS_ALL: break;
				default: process = false; break;
				}
				break;
				
			case 5:   // Adding individuals to the system
				switch(cname){
				case SPECIES: break;
				
				case PARAM_MULT:
					if(model.mode != PPC) process = false;
					break;
				
				case ADD_POP: case REMOVE_POP: case ADD_IND: 
					if(use_sim_ic) process = false;
					break;
					
				case ADD_POP_SIM: case REMOVE_POP_SIM: case ADD_IND_SIM:
					if(!use_sim_ic) process = false;
					break;
				
				case ADD_POP_POST_SIM: case REMOVE_POP_POST_SIM: case ADD_IND_POST_SIM:
					if(model.mode != PPC) process = false;
					else{
						//if(model.details.param_only) process = false;
					}
					break;
					
				default: process = false; break;
				}
				break;
				
			case 6:   // In the last pass everything else
				switch(cname){
				case DATA_DIR: 
				case SIMULATION: case INFERENCE: case POST_SIM:
				case PARAM: case DERIVED: case DEFINE:
				case ADD_POP: case ADD_POP_SIM: case ADD_POP_POST_SIM:
				case REMOVE_POP: case REMOVE_POP_SIM:  case REMOVE_POP_POST_SIM:
				case ADD_IND: case ADD_IND_SIM: case ADD_IND_POST_SIM: 
				case PARAM_MULT:
				case COMP: case COMP_ALL: case IND_EFFECT:
				case TRANS: case TRANS_ALL:
					process = false;
					break;
					
				case INIT_POP_SIM: case REMOVE_IND_SIM: case MOVE_IND_SIM:
				case FORCED_TRANS_IND_SIM:
					if(!use_sim_ic && model.mode != DATA_SHOW && model.mode != DATA_DEL) process = false;
					break;
					
				case INIT_POP: case REMOVE_IND: case MOVE_IND:
				case FORCED_TRANS_IND_INF:
				case COMP_DATA: case TRANS_DATA: case TEST_DATA: case POP_DATA: case POP_TRANS_DATA:
				case IND_EFFECT_DATA: case IND_GROUP_DATA:
				case GENETIC_DATA: case WAIFW_DATA:
					if(use_sim_ic) process = false;
					break;
				
				default: break;
				}
			}
				
			if(model.mode != SIM){ 
				if(cname == TEST_AND_CULL_SIM) process = false;
			}
				
			if(model.mode == PPC){ // If PPC then do not load any data
				switch(cname){
				case INIT_POP_SIM: 
				case ADD_POP_SIM: case REMOVE_POP_SIM: case ADD_IND_SIM:
				case REMOVE_IND_SIM: case MOVE_IND_SIM:
				case FORCED_TRANS_IND_SIM:
					if(!use_sim_ic) process = false;
					break;
					
				case COMP_DATA: case TRANS_DATA: case TEST_DATA:
				case POP_DATA: case POP_TRANS_DATA: case IND_EFFECT_DATA:
				case IND_GROUP_DATA: case GENETIC_DATA: case WAIFW_DATA:
					process = false;
					break;
					
				default: break;
				}	
			}
				
			if(process == true){
				process_command(line,loop,use_sim_ic);
			
				if(terminate == true){
					output_error_messages(err_mess,true);
					return;
				}
			}
		}
		line_num = UNSET;
			
		switch(loop){
		case 1: 
			calculate_timepoint();
			switch(model.mode){
			case SIM:
				if(num_sim == 0) alert_import("The 'simulation' command must be specified."); 
				break;
				
			case INF: case EXT:
				if(num_inf == 0) alert_import("The 'inference' command must be specified."); 
				break;
				
			case PPC: 
				if(num_inf == 0) alert_import("The 'inference' command must also be specified for posterior simulation."); 
				if(num_ppc == 0) alert_import("The 'post-sim' command must be specified.");
				break;
			
			case DATA_SIM: case DATA_SHOW: case DATA_DEL: case DATA_CLEAR: break;
			
			case TORNADO_SETUP: case TORNADO_RESULT: case SCAN_SETUP: case SCAN_RESULT:
				emsg("SHould not be here");
				break;
			
			case COMPRESS: case DECOMPRESS: break;
			
			case MODE_UNSET:
				break;
			}
			break;
		case 2: 
			check_comp_structure(); 
			break; 		
		}
	}
	
	output_error_messages(err_mess);
	
	if(no_proc) return;
	
	check_param_define_all();
	
	print_diag("start");
	
	check_memory_too_large();
	
	output_error_messages(err_mess);
	
	percentage(5,100,sup);
	
	auto inf = false; if(model.mode == INF || model.mode == EXT) inf = true;
	
	print_diag("loaded");
	
	set_contains_source_sink();        // Sets flag to determine if source or sink
	
	set_trans_tree();                  // Sets if there is a transition tree
	
	create_population_erlang();        // If a population-based model convert erlang to rate
	
	percentage(10,100,sup);
	
	print_diag("loaded1");
	
	determine_branching();             // Determines which transitions branch from compartments
	
	print_diag("loaded2");
	
	bp_create_unset();                 // Substitutes "*" with the expression form branching prob
	
	print_diag("loaded3");
	
	if(false) convert_exp_mean_nm();    // Converts from EXP_MEAN to EXP_MEAN_NM TURN OFF
	
	markov_bp_convert();               // If all branches are rates then removes branching

	print_diag("loaded4");
	percentage(15,100,sup);
	
	//population_bp_rate_combine();      // Combines branching probabilities with rates in population model
	
	print_diag("loaded5");
	
	check_initial_pop_error(true);     // Determines if initial population is specified correctly

	print_diag("loaded6");
	
	check_import_correct();            // Checks import has been successfully acheived

	print_diag("loaded7");
	percentage(20,100,sup);

	global_comp_trans_init();          // Creates global compartments and transitions
	
	print_diag("loaded8");

	for(auto &sp : model.species){	
		sp.initialise_data(model.mode);  // Extracts data structures from data sources
		for(const auto &wa : sp.warn) alert_line(wa.te,wa.line_num);    
	}
	
	percentage(25,100,sup);
	
	print_diag("loaded9");
	
	model.set_hash_all_ind();           // Sets a hash table for all individuals
	
	check_memory_too_large();
	
	add_genetic_data();                // Adds genetic data (potentially multi-species)
	
	add_waifw_data();                  // Adds waifw data (potentially multi-species)
	
	source_rate_divide();              // Divides equations for source rates
	
	print_diag("h1");

	percentage(30,100,sup);
	
	model.convert_fix_pr_const();      // Converts any fixed priors to constants
	
	print_diag("h1a");
	
	create_equations(30,60);           // Creates equation calculations

	model.assign_obs_model_param();    // Determines if parameters part of the observation model or not

	if(equation_check){                // This is used in debugging to independently check equations correct
		model.create_equation_check();
	}
	
	print_diag("h1b");

	check_reparam_spline();            // Checks if reparameterised parameters contain splines
	
	print_diag("h1bb");

	check_eqn_fixed_time();            // Checks when t=... are used in populations
	
	print_diag("h1c");

	//combine_populations();             // Combines together populations which appear together
	
	print_diag("h1d");
	
	output_error_messages(err_mess);

	print_diag("h1e");

	check_derived_order();             // Checks to see if derived quantities do not use derived quanties yet to be calculated  

	print_diag("h1f");

	check_memory_too_large();          // Checks if the memory requirement is too large

	percentage(60,100,sup);
	
	print_diag("h1g");
	
	further_simplify_equations(60,70); // Simplifies equations as much as possible

	percentage(70,100,sup);
	
	print_diag("h1h");
	
	for(auto &sp : model.species){     // Classifies observed transitons as trans, source, or sink
		sp.set_ob_trans_ev(model.eqn);
	}

	print_diag("h1i");
	set_trans_tree_output();           // If no genetic data only apply trans tree at end
	
	model.setup_regraft_sampler();     // If required, sets up a sampler for regrafting
	
	for(auto &eqn : model.eqn){        // Sets up reference (pop_ref, param_ref) in equations
		eqn.setup_references();
	}	
	
	check_infected_compartments();     // Checks infected compartments are correctly specified
	
	add_eqn_warnings();
	
	output_error_messages(err_mess);

	check_reparam_time();              // Checks if reparameterised equations involve time
	
	model.set_ieg_ref();               // Sets ieg_ref which references ind effect groups
	
	print_diag("h1j");
	map_ind_effect();                  // Maps individual effects with groups

	set_param_use();                   // Sets which parameters are used in the model
	
	print_diag("h1k");
	
	set_param_parent_child();          // Sets parent child relationships for parameters
	
	print_diag("h1l");
	
	if(false) exp_nm_convert();        // If doesn't contain a population then EXP_RATE -> EXP_RATE_NM     TURN OFF
	
	print_diag("h1m");
	
	setup_obs_trans();                 // Sets up obs_trans
	
	print_diag("h1n");
	
	setup_obs_trans_is_one();          // Sets up obs_trans is_one
	
	print_diag("h1o");
	
	create_nm_trans();                 // Creates a list of possible non-Markovian transitions

	print_diag("h2");
	
	source_equation_comp();            // Attaches compartments to source equations

	print_diag("h3");
	
	create_markov_eqn();               // Works out which equations are Markovian
	
	print_diag("h4");
	
	create_markov_comp_gl();           // Works out which markov_eqn applied to a compartment 
	
	print_diag("h5");
	
	check_memory_too_large();
	
	print_diag("h6");

	create_pop_ref();                  // Create reference to pop in comp_gl
	
	print_diag("h8");
	
	create_param_vector();             // Creates an overall parameter vector

	model.set_omega_pv();              // Sets param vec which determines covariance matrices

	check_memory_too_large();
	
	print_diag("h9");
	
	create_spline();                   // Creates any splines in the model

	print_diag("h9a");

	create_markov_eqn_pop_ref();       // Works out which populations affect which markov eqns (and vice versa)
	
	model.set_pop_reparam_th();        // If model contains tvreparam creates reference from pop to th
	
	print_diag("h10");
	
	ind_fix_eff_group_trans_ref();     // References markov eqns and nm_trans ind_eff_group and fix_effect
	
	print_diag("h11");
	
	ind_fix_eff_pop_ref();             // References populations in ind_effect and fix_effect
	
	switch(model.mode){                // Works out a convertion from tr to trg
	case INF: case PPC: case EXT: case DATA_SIM: create_trg_from_tr(); break;
	default: break;
	}
	
	print_diag("h12");
	
	set_tra_ie_fe_affect();            // Sets which ie affect transitions
	
	set_tr_leave_markov();             // Sets Markov transitions leaving compartment    
	
	print_diag("h13");
	
	set_multi_trans_cl();              // Sets if transitions in multiple classification
	
	print_diag("h14");
		
	set_tr_connected();                // Determines if global transitions are connected
	
	for(auto &sp : model.species){     // Determines if individual sampler needed
		if(inf) sp.set_ind_samp_needed(model.eqn);     
	}

	set_comp_period();                 // Determines if compartemnt begins or ends a transition period
	
	set_comp_terminal();               // Determines if a compartment is terminal
	
	set_sink_exist();                  // Determines if a sink exists
	
	set_eqn_ind_eff_exist();           // Sets if ind_eff exist in equations

	//set_pop_speedup();                // Sets speedup for update_ind when population is changed
 	
	print_diag("h15");
		
	percentage(75,100,sup);

	for(auto &eqn : model.eqn){         // Sets up linear factors for equations
		eqn.set_linear_param();
	}	

	model.create_precalc_equation();    // Extracts precalculations (for non-population parts of equations)

	print_diag("h15a");
	
	Hash hashw, hashpc;
	model.extract_popcomb(hashw,hashpc);// Extracts linear combinations of populations from equations
	
	create_markov_eqn_popcomb_ref();    // Works out which popcomb affects markov eqns 
	
	linearise_eqn(75,85);               // Tries to linearise equations in terms of pops
	
	model.set_pop_grad_ref();
	
	print_diag("h15b");
	
	print_diag("h15c");
	
	//linearise_precalc();              // References precalculation in linearisation
	
	print_diag("h15d");
	
	//model.precalc_eqn.print_calc();   // Print precalculation (for diagnostic purposes)
	
	//for(auto &eqn : model.eqn) eqn.print_calculation();
	
	model.precalc_affectQ();            // Works out how precalc affected by changes in parameters  
	
	print_diag("h15e");
	
	model.create_precalc_derive();      // Extracts precalculations for derived quantities
	
	model.extract_popcomb_derive(hashw,hashpc); // Extracts linear combinations for derived quantities
	
	//model.print_popcomb();            //  Prints popcomb (for diagnostic purposes)

	print_diag("h15f");
	
	model.set_eqn_precalcnum();       // Sets the correct numbers for precalculation
	
	model.set_precalc_init();           // Sets the initial value for precalc
	
	model.set_popcombw_not_const();     // Sets list of non-constant popcombw
	
	print_diag("h15g");
	
	model.set_param_spec_precalc();     // Sets precalculation for parameter value
	
	print_diag("h16a");
	
	model.set_spec_precalc_sample();    // Sets precalculation to be done after sampling 
	
	print_diag("h16b");
		
	//model.set_spec_precalc_all();       // Sets all precalculation to be done 
	
	model.set_spec_precalc_time();      // Sets update for precalc at different times (for tv reparam)
	
	print_diag("h16c");
		
	model.set_pop_list();               // Sets population list within species

	print_diag("h16d");
	
	for(auto &sp : model.species){      // Sets properties related to when Markov equations must be updated
		sp.set_markov_eqn_update(model.eqn,model.param);      
	}
	
	print_diag("h16e");
		
	//model.print_precalc();              // Outputs pre-calculation (for diagnostic purposes)
	
	setup_der_func_eqn();               // Sets up equations for derived functions

	print_diag("h16f");
	
	check_memory_too_large();
	
	print_diag("h16g");
		
	percentage(85,100,sup);
	
	if(inf) param_affect_likelihood(); // Works out how changes to parameters affect likelihoods
	
	print_diag("h16h");
		
	check_memory_too_large();
	
	print_diag("h16i");
	
	check_param_used();                // Checks all defined parameters used in the model (and vice versa)
	
	percentage(90,100,sup);
	
	print_diag("h18");
	
	for(auto &sp : model.species){	
		sp.create_tra_markov_tree();     // Creates sampler used to sample Markov events
		print_diag("create markov tree");
	
		sp.init_pop_trans_ref();         // Initialises reference from global transition to obs   
		print_diag("init_pop_trans");
		
		sp.init_pop_data_ref();          // Initialises reference from global compartment to obs         
		print_diag("ipop data ref");
		
		sp.set_ie_data();                // Sets any individual effect data
	
		for(const auto &wa : sp.warn) alert_line(wa.te,wa.line_num);    
	}
	
	percentage(95,100,sup);
	
	print_diag("h19");
	
	if(inf) create_island();                   // Works out how interconnected compartments are
	
	print_diag("h20");
	
	setup_trans_infection();                   // Sets up information about infection down transitions (for trans-tree)
	
	for(auto &sp : model.species){
		sp.create_ind_noobs();                   // Creates an "individual" with no observation
	}
	
	create_trig_ev_ref();                      // Generates trig_ev_ref (events on individual timelines)
	create_cl_trig_ev_ref();                   // Generates cl_trig_ev_ref (used in sampling)
	
	set_precalc_nm_rate();                     // Determines if nm_rate can be precalculated
	
	set_tr_enter();                            // Sets transitions entering compartment
 	  
	if(inf) set_joint_param_event();           // Sets any joint parameter and event proposals
	
	set_init_c_set();                          // Determines if initial compartment is set
	
	if(inf){ 
		set_local_ind_init();                    // Initialises local individual changes
		set_comp_global_convert();               // Sets comp_global_convert		
	}
	
	set_tra_global_time_vari();                // Sets the time varying parameter for transitions
	
	set_ind_variation();                       // Sets flag determining if individual variation
	
	set_cgl_begin_nm();                        // Determines if glob comp starts nm 
	
	set_cgl_tr_source_sink();                  // Sets trg reference from compartments
	
	set_param_state_output();                  // Determines which parameters are output in state

	model.set_param_direct_sample();    // Works out which parameters can be directly sampled from
	
	//set_omega_fl();                          // Sets a flag if param in in omega
	
	if(model.trans_tree){
		set_inf_cause();                         // Ref to see the population which causes infection 
	}
	
	if(model.mode == PPC && model.sample.size() == 0){
		alert_import("Posterior samples (from the commands 'param-inf' and 'state-inf') must be specified for 'post-sim' to be run. Please run inference before posterior simulation.");
	}		
	
	if(model.mode == EXT && model.sample.size() == 0){
		alert_import("Posterior samples (from the commands 'param-inf' and 'state-inf') must be specified for 'ext' to be run.");
	}		

	if(model.mode == PPC) set_ppc_resample();
	
	check_markov_or_nm();                      // Checks that transition are either markovian or non-markovian
		
	check_nm_pop();                            // Checks no population in species for nm trans	
	
	set_seed(mpi.core,model.details,seed);     // Sets the psuedo random nunber generator 
	
	percentage(100,100,sup);
	
	output_error_messages(err_mess,true);
   
	print_diag("Finish");
	
	check_memory_too_large();
	  
	reduce_memory();                         // Looks at removing things not needed
	
	print_diag("Reduce memory");
		
	model.check_all_linear();                // Use for diagnostics
	   
	//if(true) param_eqn_mem();
	//wait();
	
	if(profiling) profile_memory();
	//profile_memory();
}


/// Converts from text lines to command lines
vector <CommandLine> Input::extract_command_line(vector <string> lines)
{
	vector <CommandLine> command_line;
	
	for(auto j = 0u; j < lines.size(); j++){
		line_num = j;
		
		auto trr = trim(lines[j]);
	
		auto flag = false;                    // Ignores line if empty or commented out
		if(trr.length() == 0) flag = true;
		if(trr.length() >= 2 && trr.substr(0,2) == "//") flag = true;
		if(trr.length() >= 1 && trr.substr(0,1) == "#") flag = true;
		
		if(flag == false){
			while(trr.length() > 3 && trr.substr(trr.length()-3,3) == "\"[["){
				j++;
				vector <string> file_lines;
				string file_name = "$FILE"+to_string(files.size())+"&";
				while(j < lines.size()){
					const auto &li = lines[j];
					auto te = trim(li);
					if(te.length() >= 3 && te.substr(0,3) == "]]\""){
						trr += file_name+te;
						break;
					}
					file_lines.push_back(li);
					j++;
				}
				
				if(j == lines.size()){
					alert_import("Cannot find line with ']]\"' to specify end of file");
					break;
				}
				
				FileStore file_st;
				file_st.name = "[["+file_name+"]]";
				file_st.lines = file_lines;
				file_st.sep = ',';
				files.push_back(file_st);
			}
			
			auto line = get_command_tags(trr,line_num);
			if(line.emsg != "") alert_import(line.emsg,line.fatal);
	
			if(line.command != EMPTY){
				command_line.push_back(line);
			}				
		}
	}
	
	return command_line;
}
	
	
/// Loads up any data files
void Input::load_data_files(vector <CommandLine> &command_line)
{
	set_data_directory(command_line);
	
	for(auto j = 0u; j < command_line.size(); j++){
		const auto &cl = command_line[j];
			
		for(auto k = 0u; k < cl.tags.size(); k++){
			const auto &tag = cl.tags[k];
			
			auto na = tag.name;
			
			auto ty = 0u;
			
			if(na == "value" || na == "prior-const" || na == "constant" || na == "reparam" || na == "text"){ 	ty = 1;
			}
			
			if(na == "file" || na == "boundary" || na == "prior-split" || na == "dist-split" || 
		   na == "A" || na == "Ainv" || na == "A-sparse" || na == "pedigree" || na == "X" || 
			 na == "ind-list" || na == "factor-weight" || na == "region") ty = 2;
			 
			auto file = tag.value;
			switch(ty){
			case 0:   // Definitely not a file
				if(is_file(file)){
					string extra;
					if(na == "prior"){
						extra = " The tag 'prior-split' can be used to specify priors separately for each parameter element."; 
					}
					
					if(na == "dist"){
						extra = " The tag 'dist-split' can be used to specify distributions separately for each parameter element."; 
					}
					alert_line("A data table was not expected for '"+na+"'."+extra,cl.line_num);
				}
				break;
			
			case 1: // Maybe a file 
			case 2: // Should be a file
				if(is_file(file)){
					auto k = 0u; while(k < files.size() && files[k].name != file) k++;
					if(k == files.size()){
						if(datadir == "") alert_import("The 'data-dir' command must be set");
							
						auto full_name = datadir+"/"+file; 
						ifstream fin(full_name);
						if(!fin) alert_input("File '"+full_name+"' could not be loaded");
						
						vector <string> lines;
						
						string line;
						do{
							getline(fin,line);
							remove_cr(line);
							if(line != "") lines.push_back(line);
							if(fin.eof()) break;
						}while(true);
	
						FileStore file_st;
						file_st.name = file;
						file_st.lines = lines;
						file_st.sep = ',';
						auto end = file.substr(file.length()-4); if(end == ".tsv") file_st.sep = '\t';
						files.push_back(file_st);
					}
				}
				else{
					if(ty == 2){
						alert_line("A data table was expected for '"+na+"'.",cl.line_num);
					}
				}
				break;
			}
		}
	}
}


/// Replaces any triangular brackets
void Input::replace_tri_brac(string &te) const
{
	te = replace(te,"〈","<");
	te = replace(te,"〉",">");
}


/// Removes escape within different command lines
void Input::remove_escape_command_line(vector <CommandLine> &command_line) const 
{	
	for(auto &cl : command_line){
		for(auto &ta : cl.tags){
			if(is_file(ta.value) == false){
				remove_escape_char(ta.value);
			}
		}
	}
	
	if(false){
		for(auto &cl : command_line){
			cout << cl.command_name << endl;
			for(auto ta : cl.tags){
				cout << ta.name << " = " <<  ta.value << " tag" << endl;
				if(is_file(ta.value) == false) cout << "not" << endl;
			}
		}
	}
}

/// Adds text escape characters
void Input::remove_escape_char_lines(vector <string> &lines) const 
{
	for(auto &va : lines) remove_escape_char(va);
}


/// Adds text escape characters
void Input::remove_escape_char(string &te) const
{ 
	string str = "〈";
	vector <string> str_list;
 
	str_list.push_back("〈");
	str_list.push_back("〉");
	str_list.push_back("\\");
	
	auto fl = false;
	for(auto i = 0u; i < te.length(); i++){
		for(const auto &str : str_list){
			if(te.substr(i,str.length()) == str) fl = true;
		}
		if(fl) break;
	}
	if(fl == false) return;
	
	te = replace(te,"〈","<");
	te = replace(te,"〉",">");
	
	auto i = 0u;
	while(i < te.length()){
		string sq = "′";
		if(te.substr(i,sq.length()) == sq){   // Converts prime to single quote
			te = te.substr(0,i)+"'"+te.substr(i+sq.length());
		}
			
		if(te.substr(i,1) == "\\"){
			auto j = 0u; 
			while(j < escape_char.size() && te.substr(i,escape_char[j][0].length()) != escape_char[j][0]) j++;
			if(j < escape_char.size()){
				te = te.substr(0,i)+escape_char[j][1]+te.substr(i+escape_char[j][0].length());
			}
			else i++;
		}
		else i++;
	}
}


/// Error message for imported file 
void Input::alert(string st)                               
{
	add_error_mess(UNSET,st,ERROR_FATAL);
	
	if(fatal_error() == true && error_mess.size() >= ERR_MSG_MAX){
		output_error_messages("Total error limit exceeded");
	}
}


/// Adds a new error message to the list
void Input::add_error_mess(unsigned int line_num, string st, ErrorType type)
{
	if(type == ERROR_WARNING && sup) return; // Suppresses warning under simulation study
	
	add_full_stop(st);
	
	ErrorMess em;
	em.line_num = line_num;
	em.error = st;
	em.type = type;
	
	// Makes sure message is not repeated
	auto i = 0u; 
	while(i < error_mess.size() && !(error_mess[i].type == type && 
	  (error_mess[i].error == st || (error_mess[i].line_num == line_num && line_num != UNSET)))){
		i++;
	}
	
	if(i == error_mess.size()) error_mess.push_back(em);	
}

 
/// Error message for imported file 
void Input::alert_import(string st, bool fatal)   
{
	add_error_mess(line_num,error_line+st,ERROR_FATAL);
	
	if(fatal){
		output_error_messages(err_mess); 
	}
	
	if(fatal_error() == true && error_mess.size() >= ERR_MSG_MAX){
		output_error_messages("Total error limit exceeded");
	}
}


/// Adds any previous messages and puts a final fatal error message
void Input::alert_emsg_input(string te) const
{
	output_error_messages(err_mess); 
	emsg_input(te);
}


/// Error message for imported file (for specific line)
void Input::alert_line(string st, unsigned int line, bool fatal)                         
{
	add_full_stop(st);
	
	auto i = 0u; while(i < error_mess.size() && error_mess[i].line_num != line) i++;
	if(i == error_mess.size() || line == UNSET){
		add_error_mess(line,st,ERROR_FATAL);
	}

	if(fatal_error() == true && error_mess.size() >= ERR_MSG_MAX){
		output_error_messages("Total error limit exceeded");
	}
	
	if(fatal){
		output_error_messages(err_mess); 
	}
}


/// Alerts that an equation is incorectly specified
void Input::alert_equation(const EquationInfo &eqi, const string &warn)
{
	alert_line("For equation '"+eqi.te_raw+"': "+warn,eqi.line_num,true); 
}


/// Error message for imported file
void Input::alert_warning(string st)                               
{
	add_error_mess(line_num,st,ERROR_WARNING);
}


/// Error message for imported file (for specific line)
void Input::alert_warning_line(string st, unsigned int line)                               
{
	add_error_mess(line,st,ERROR_WARNING);
}


/// Determines if there has been a fatal error
bool Input::fatal_error() const 
{
	for(auto i = 0u; i < error_mess.size(); i++){
		if(error_mess[i].type == ERROR_FATAL) return true;
	}
	if(terminate) return true;
	
	return false;
}


/// Outputs all the error messages
void Input::output_error_messages(string te, bool end) const 
{
	if(op() && (fatal_error() || end)){
		if(!com_op && error_mess.size() > 0) cout << endl;
		for(const auto &em : error_mess){
			if(!(em.type == ERROR_WARNING && model.data_mode())){
				if(!com_op && em.line_num < lines.size()){ 	
					cout << "\033[32m";
					cout <<  "Line " << em.line_num+1 << ": ";
					cout << "\033[0m";
					cout << add_escape_char(lines[em.line_num]) << endl;
				}

				switch(em.type){
				case ERROR_FATAL: display_error(em.error,false);	break;
				case ERROR_WARNING: display_warning(em.error); break;
				}
				cout << endl << endl;
			}
		}
	}
	
	if(fatal_error() == true){
		if(op()){
			if(te == err_mess && error_mess.size() == 1) te = err_mess_sing;
			cout << te << endl << endl;
		}
		end_code();
	}
}


/// Processes a given command
void Input::process_command(const CommandLine &cline, unsigned int loop, bool use_sim_ic)
{
	cline_store = cline;
	all_row = UNSET;
	
	//cout << cline.command_name << " COMMAND PROCESS" << endl;
	
	auto nem = error_mess.size();
	
	auto cname = cline.command;
	
	//cout << cline.command_name << " COMMAND" << endl;
	
	switch(cname){
	case SPECIES: if(!species_command(loop)) terminate = true; break;
	case CLASS: if(!classification_command(loop)) terminate = true; break;
	case SET: set_command(); break;
	case CAMERA: camera_command(); break;
	case COMP: if(!compartment_command()) terminate = true; break;
	case COMP_ALL: if(!compartment_all_command()) terminate = true; break;
	case TRANS: if(!transition_command()) terminate = true; break;
	case TRANS_ALL: if(!transition_all_command()) terminate = true; break;
	case DATA_DIR: datadir_command(); break;
	case DESC: description_command(); break;
	case LABEL: label_command(); break;
	case BOX: box_command(); break;
	case PARAM: param_command(); break;
	case DEFINE: define_command(); break;
	case DERIVED: derived_command(); break;
	case SIMULATION: if(!simulation_command()) terminate = true; break;
	case INFERENCE: if(!inference_command()) terminate = true; break;
	case POST_SIM: if(!post_sim_command()) terminate = true; break;
	
	case IND_EFFECT: ind_effect_command(); break;
	case FIXED_EFFECT: fixed_effect_command(); break;
	case PARAM_MULT: param_mult_command(); break;
	case PROPOSAL_INFO: proposal_info_command(); break;
	
	case INIT_POP_SIM:
	case ADD_POP_SIM: case REMOVE_POP_SIM: 
	case ADD_IND_SIM: case REMOVE_IND_SIM: case MOVE_IND_SIM: 
	case FORCED_TRANS_IND_SIM:
	case SET_IND_EFFECT_SIM:
		if(use_sim_ic || model.data_mode()) import_data_table_command(cline,true);
		else alert_warning("Line ignored because not need for simulation");
		break;
	
	case ADD_POP_POST_SIM: case REMOVE_POP_POST_SIM: 
	case ADD_IND_POST_SIM: case REMOVE_IND_POST_SIM: case MOVE_IND_POST_SIM:
	case FORCED_TRANS_IND_POST_SIM:
	case SET_IND_EFFECT_POST_SIM:
		if(model.mode == PPC && !use_sim_ic) import_data_table_command(cline,true);
		else{
			if(model.data_mode()) import_data_table_command(cline,false);
			else alert_warning("Line ignored because not need for simulation");
		}
		break;
		
	case TEST_AND_CULL_SIM: test_and_cull_command(); break;
	
	case INIT_POP: 
	case ADD_POP: case REMOVE_POP:
	case ADD_IND: case REMOVE_IND: case MOVE_IND: 
	case FORCED_TRANS_IND_INF:
	case COMP_DATA: case TRANS_DATA:
	case TEST_DATA: case POP_DATA: case POP_TRANS_DATA: 
	case GENETIC_DATA: case WAIFW_DATA:
	case SET_IND_EFFECT_INF:
	case IND_EFFECT_DATA:
	case IND_GROUP_DATA:
		if(!use_sim_ic && !model.data_mode()) import_data_table_command(cline,true);
		else{
			if(model.data_mode()) import_data_table_command(cline,false);
			else{
				string ty = "simulation"; if(model.mode == INF || model.mode == EXT) ty = "inference";
				
				alert_warning("Line ignored because not need for "+ty);
				for(auto &ta : cline_store.tags) ta.done = 1;
			}
		}
		break;
	
	case SIM_PARAM: dummy_file_command(); break;
	case SIM_STATE: sim_state_command(); break;
	case POST_SIM_PARAM: case POST_SIM_STATE: dummy_file_command(); break;
	case INF_PARAM_STATS: inf_param_stats(); break;
	case INF_PRED_ACC: inf_pred_acc(); break;
	case SIM_WARNING: case INF_WARNING: case PPC_WARNING: warning_command(); break;
	case INF_DIAGNOSTICS: dummy_file_command(); break;
	case INF_GEN: dummy_file_command(); break;
	case INF_PARAM: inf_param_command(); break;
	case INF_STATE: inf_state_command(); break;
		
	case MAP: map_command(); break;
		
	case TRANS_DIAG: 
		dummy_file_command();
		break;
		
	case IC_DATA:
		alert_import("Command '"+cline.command_name+"' can only be used with 'data-sim'");
		break;
		
	default: alert_import("Command '"+cline.command_name+"' not recognised"); return;
	}
	
	// Checks if all tags are used
	auto error = false;
	for(auto e = nem; e <  error_mess.size(); e++){
		if(error_mess[e].type == ERROR_FATAL) error = true;
	}

	if(error == false){
		const auto &tags = cline_store.tags;
		for(auto n = 0u; n < tags.size(); n++){
			if(tags[n].done != 1){ 
				alert_warning("Tag '"+tags[n].name+"' not used"); return;
			}
		}
	}
}


/// Gets the value of a tag
string Input::get_tag_value(string st)                                   
{
	auto &tags = cline_store.tags;

	tag_find = st;
	for(auto i = 0u; i < tags.size(); i++){
		if(tags[i].name == st){ tags[i].done = 1; return tags[i].value;}
	}
	
	return "";
}


/// Gets the value of a tag from a specified list
string Input::get_tag_val(string st, vector <Tag> &tags) 
{
	tag_find = st;
	for(auto i = 0u; i < tags.size(); i++){
		if(tags[i].name == st){ tags[i].done = 1; return tags[i].value;}
	}
	return "";
}


/// Error massage if a tag cannot be found
void Input::cannot_find_tag(bool fatal)                                   
{
	string te = "Cannot find the '"+tag_find+"' tag for '"+cline_store.command_name+"'";
	
	alert_import(te,fatal);
}


/// Checks is a particular value is one of a list of possible options
unsigned int Input::option_error(string na, string te, const vector <string> &pos, const vector <unsigned int> &conv)
{
	if(pos.size() != conv.size()){ 
		alert_import("Options do not match up",true); return UNSET;
	}
	
	auto k = find_in(pos,te);
	if(k != UNSET) return conv[k];
	
	auto st = "'"+na+"' has a value '"+te+"' but should be chosen from one of the following options: ";
	for(auto i = 0u; i < pos.size(); i++){
		if(i != 0){
			if(i+1 == pos.size()) st += " or ";
			else st += ", ";
		}
		st += "'"+pos[i]+"'";
	}
	
	alert_import(st,true);
	return UNSET;
}


/// Checks if lat and lng are correctly specified
bool Input::check_latlng_error(double lat, double lng, bool fatal)
{
	if(lat > 90 || lat < -90){ 
		alert_import("For 'lat' the value '"+tstr(lat)+"' must be in the range -90 to 90",fatal); 
		return true;
	}
	
	if(lng > 180 || lng < -180){ 
		alert_import("For 'lng' the value '"+tstr(lng)+"' must be in the range -180 to 180",fatal); 
		return true;
	}

	return false;
}


/// Checks if a string is a number
bool Input::is_number(string num, string tag, bool fatal)
{
	auto x = number(num);
	if(x == UNSET){
		alert_import("For '"+tag+"' the value '"+num+"' must be a number",fatal); 
		return false;
	}
	return true;
}


/// Checks if a string is a positive number
bool Input::is_positive(string num, string tag, bool fatal)
{
	auto val = number(num);
	if(val == UNSET || val <= 0){
		alert_import("For '"+tag+"' the value '"+num+"' must be a positive number",fatal); 
		return false;
	}
	return true;
}


/// Checks if a string is between zero and one
bool Input::is_zeroone(string num, string tag)
{
	auto val = number(num);
	if(val == UNSET || val < 0 || val > 1){
		alert_import("For '"+tag+"' the value '"+num+"' must be between 0 and 1"); 
		return false;
	}
	return true;
}


/// Maps from individual effects on species to those stored in IEgroups
void Input::map_ind_effect()
{
	for(auto p = 0u; p < model.species.size(); p++){
		auto &sp = model.species[p];
		
		// Links from ind_effect to ind_effect_group
		for(auto i = 0u; i < sp.ind_effect.size(); i++){
			auto &ie = sp.ind_effect[i];
			auto name = ie.name;
				
			auto flag = false;
			for(auto j = 0u; j < sp.ind_eff_group.size(); j++){
				auto &ieg = sp.ind_eff_group[j];
				for(auto k = 0u; k < ieg.list.size(); k++){
					if(ieg.list[k].name == name){
						ieg.list[k].index = i;
						ie.index = j;
						ie.num = k;
						flag = true;
						break;
					}
				}
				if(flag == true) break;
			}
			
			if(flag == false){
				alert_line("Individual effect '"+name+"' is not defined using the 'ind-effect' command.",ie.line_num);
			}
		}
		
		for(auto j = 0u; j < sp.ind_eff_group.size(); j++){
			const auto &ieg = sp.ind_eff_group[j];
			for(auto k = 0u; k < ieg.list.size(); k++){
				const auto &li = ieg.list[k];
				if(li.index == UNSET){
					alert_line("Individual effect '"+li.name+"' not used in the model.",ieg.line_num,true);
				}
			}
		}
		
		// Works out parameter references for omega
		for(auto i = 0u; i < sp.ind_eff_group.size(); i++){
			auto &ieg = sp.ind_eff_group[i];
			
			//auto N = ieg.list.size();
			
			//ieg.omega.resize(N); 	for(auto j = 0u; j < N; j++) ieg.omega[j].resize(N);
			
			auto name = "Ω^"+ieg.name;
		
			auto th = 0u; while(th < model.param.size() && model.param[th].name != name) th++;
						
			if(th == model.param.size()){
				alert_line("Parameter '"+name+"' must be specified for these individual effects",ieg.line_num);
			}
			
			ieg.th = th;
			
			auto &par = model.param[th]; 
			
			IEGref iegr; iegr.p = p; iegr.i = i;
			par.ieg_ref.push_back(iegr);
			
			par.used = true;
			/*
			if(N == 1){
				auto name = "Ω"+ieg.name;
			}
			else{
				emsg("here");
				for(auto j = 0u; j < N; j++){
					for(auto jj = j; jj < N; jj++){
						auto ie1 = ieg.list[j].name, ie2 = ieg.list[jj].name;
						auto sup = "^"+ie1+","+ie2;
						
						string name;
						if(j == jj) name = "Ω"+sup;
						else name = "ω"+sup;
						
						auto th = 0u; while(th < model.param.size() && model.param[th].name != name) th++;
						
						if(th == model.param.size()){
							alert_line("Parameter '"+name+"' must be specified for these individual effects",ieg.line_num);
						}
						else{
							ieg.omega[j][jj] = th;
							ieg.omega[jj][j] = th;
							model.param[th].used = true;
						}
					}
				}		
			}
			*/
		}
	}
}


/// Checks if a parameter has been used or not
void Input::check_param_used()
{
	for(const auto &par : model.param){
		if(par.used == false){
			if(model.mode != PPC){
				alert_warning_line("Parameter '"+par.full_name+"' is not used in the model",par.line_num);
			}
		}
	}
	
	for(const auto &def : model.define){
		if(def.used == false){
			if(model.mode != PPC){
				alert_warning_line("Definition '"+def.full_name+"' is not used in the model",def.line_num);
			}
		}
	}
}


/// Convert parameter to paramvec in a spline
void Input::calc_conv_param_vec(vector <Calculation> &calcu, const vector <ParamRef> &param_ref)
{
	for(auto &ca : calcu){
		for(auto &it : ca.item){
			if(it.type == PARAMETER){
				if(it.num >= param_ref.size()) alert_emsg_input("Out of range0");
				const auto &pr = param_ref[it.num];
				const auto &par = model.param[pr.th];
			
				it.type = PARAMVEC;
				it.num = par.get_param_vec(pr.index); 
				if(it.num == UNSET) alert_emsg_input("pvec element unset");
			}
		}
	}
}
	
	
/// Used to order parameter vector elements based on time or reparam spline
bool param_vec_ord (const ParamVecEle &pv1, const ParamVecEle &pv2)                      
{
	int pvt1 = pv1.reparam_spl_ti; if(pvt1 == UNSET) pvt1 = -1;
	int pvt2 = pv2.reparam_spl_ti; if(pvt2 == UNSET) pvt2 = -1;
	return pvt1 < pvt2; 
};  


/// Orders parameters in a vector such that only dependent on params with a smaller index
void Input::create_param_vector()
{
	auto N = model.param.size();

	vector < vector <unsigned int> > needed;
	needed.resize(N);
	
	vector <HashSimp> hash_needed;
	hash_needed.resize(N);

	for(auto th = 0u; th < N; th++){		
		const auto &par = model.param[th];
		
		for(const auto &ele : par.element){
			for(const auto &pa : ele.parent){
				auto th2 = pa.th;
				
				if(th2 == th){
					alert_import("In parameter '"+par.name+"' there is an error with one element dependent on another element");
					return;
				}
				else{
					add_to_vec(needed[th],th2,hash_needed[th]);
				}
			}				
		}
	}	
	
	print_diag("h8a");
	
	vector <bool> defined(N,false);
	
	vector <unsigned int> list;
	
	bool flag;
	do{
		flag = false;
		
		for(auto th = 0u; th < N; th++){
			if(defined[th] == false){
				auto j = 0u; while(j < needed[th].size() && defined[needed[th][j]] == true) j++;
			
				if(j == needed[th].size()){
					defined[th] = true; 	
					list.push_back(th);
					flag = true;
				}
			}
		}
	}while(flag == true);
	
	print_diag("h8b");
	
	if(list.size() != N){
		alert_import("Could not order parameters (e.g. cyclic dependencies exist such as A dependent on B and B dependent on A)");
	}

	auto T = model.details.T;

	auto reparam_spl_fl = false;
	
	vector <unsigned int> sym_list;
	
	for(auto i = 0u; i < N; i++){
		auto th = list[i];
		auto &par = model.param[th];
		
		if(par.variety != CONST_PARAM && par.variety != DYNAMIC_PARAM){	
			vector <bool> allow;   // Accounts for symmetric maxtrix
			auto sym_fl = false;
			if(model.is_symmetric(par)){
				sym_fl = true;
				sym_list.push_back(th);
				allow.resize(par.N,true);
				auto L = par.dep[0].list.size();
				for(auto j = 0u; j < L; j++){
					for(auto i = 0u; i < j; i++) allow[j*L+i] = false;
				}
			}
		
			for(auto j = 0u; j < par.N; j++){
				//if(j%100000== 0) cout << j << "/" << par.N << " jj" << endl;
				const auto &er = par.element_ref[j];
				auto ind = er.index;
				if(ind != UNSET && !er.cons && !(sym_fl && !allow[j])){
					auto &ele = par.element[ind];
					if(removeparamvec_speedup == false || ele.used == true || par.spline_info.on == true){	
						ParamVecEle pr; 
						pr.spec_precalc_after.hash.off();
				
						pr.th = th; 
						pr.index = j;
						pr.latin_sample = false;
						if(par.variety == PRIOR_PARAM || par.variety == DIST_PARAM){
							pr.prior_ref = ele.prior_ref;
							const auto &pri =  model.prior[pr.prior_ref];
							pr.latin_sample = pri.latin_sample;	
							if(pr.latin_sample) model.param_vec_latin.push_back(model.param_vec.size()); 
							pr.strictly_positive = model.is_strictly_positive(pri);
						}
						else{
							pr.prior_ref = UNSET;
						}
						pr.variety = par.variety;
						pr.reparam_time_dep = false;
						pr.reparam_spl_ti = UNSET;
						if(pr.variety == REPARAM_PARAM && par.time_dep){
							if(par.spline_info.type == SQUARE_SPL){
								pr.reparam_time_dep = true;
								par.reparam_time_dep = true;
								const auto &kn = par.spline_info.knot_tdiv;
								auto d = j%kn.size();
								pr.reparam_spl_ti = (unsigned int)(kn[d]);
								if(d+1 == kn.size()) pr.reparam_spl_ti_end = T;
								else pr.reparam_spl_ti_end = (unsigned int)(kn[d+1]);
								reparam_spl_fl = true;
							}
						}
						pr.ppc_resample = false;
						pr.direct_sample_ref = UNSET;
						
						pr.spline_ref = UNSET;
						pr.ref = UNSET;
						
						pr.prop_pos = false;
						if(pr.variety == PRIOR_PARAM || pr.variety == DIST_PARAM){
							if(model.prior[pr.prior_ref].type != FIX_PR){
								pr.prop_pos = true;
							}
						}
						
						{ // Sets the time range for parameter vector
							ParamRef pref; pref.th = th; pref.index = j;
							auto tr = get_pr_time_range(pref);
							pr.ti_min = tr.ti_min;
							pr.ti_max = tr.ti_max;
						}
						
						model.param_vec.push_back(pr);
					}
				}
			}
		}
	}

	print_diag("h8c");
	
	// Time orders parameters based on reparam_time_dep
	if(reparam_spl_fl) sort(model.param_vec.begin(),model.param_vec.end(),param_vec_ord);
	
	// Adds reference from param to param_vec
	for(auto k = 0u; k < model.param_vec.size(); k++){
		const auto &pv = model.param_vec[k];
		
		auto &par = model.param[pv.th];
		const auto &er = par.element_ref[pv.index];
		if(er.cons) emsg("cannot be constant");
		par.element[er.index].param_vec_ref = k;
	}

	// Adds in symmetric reference
	for(auto th : sym_list){
		auto &par = model.param[th];
		auto L = par.dep[0].list.size();
		for(auto j = 0u; j < L; j++){
			for(auto i = 0u; i < j; i++){
				auto k = j*L+i;
				
				auto ref = par.element_ref[k].index;
				if(ref == UNSET) emsg("reference should not be unset");
				auto &ele = par.element[ref];
	
				auto ref_rev = par.element_ref[i*L+j].index;
				if(ref_rev == UNSET) emsg("reference should not be unset");
				const auto &ele_rev = par.element[ref_rev];
				
				ele.param_vec_ref = ele_rev.param_vec_ref;
			}
		}
			
		if(false){
			for(auto j = 0u; j < par.N; j++){
				auto ref = par.element_ref[j].index;
				auto &ele = par.element[ref];
				cout << ele.param_vec_ref << ",";
			}
			cout << "ref" << endl;
		}
	}
	
	print_diag("h8d");
	
	if(false){ 
		for(auto th = 0u; th < model.param_vec.size(); th++){
			const auto &pv = model.param_vec[th];
			cout << pv.reparam_spl_ti << " " <<  model.param_vec_name(th) << " na" << endl;
		}
		emsg("param_vec");
	}
	
	// Converts parameter references in equation to param_vec
	for(auto &eq : model.eqn){
		calc_conv_param_vec(eq.calcu,eq.param_ref);
		for(auto &inte : eq.integral) calc_conv_param_vec(inte.calc,eq.param_ref);
	}
	model.nparam_vec = model.param_vec.size();

	// Creates a vector of parameters which can undergo proposals
	
	for(auto th = 0u; th < model.nparam_vec; th++){
		auto &pv = model.param_vec[th];
		if(pv.prop_pos){
			pv.ref = model.param_vec_prop.size();
			model.param_vec_prop.push_back(th);
		}			
	}
	model.nparam_vec_prop = model.param_vec_prop.size();

	print_diag("h8e");

	for(auto th = 0u; th < model.nparam_vec; th++){
		const auto &pv = model.param_vec[th];
		if(pv.reparam_time_dep){
			model.param_vec_tvreparam.push_back(th);
		}			
	}
	model.nparam_vec_tvreparam = model.param_vec_tvreparam.size();

	model.contains_tvreparam = false;
	if(model.nparam_vec_tvreparam > 0) model.contains_tvreparam = true;
	
	print_diag("h8f");
	
	if(false){
		auto imax = model.nparam_vec;
		//if(imax > 100) imax = 100;
		for(auto i = 0u; i < imax; i++){
			cout << model.param_vec_name(i) << " vec" << endl;
		}
		
		alert_emsg_input("param vec");
	}
}


/// Creates a reference to pop from comp_gl
void Input::create_pop_ref() 
{
	for(auto po = 0u; po < model.pop.size(); po++){
	//for(auto po = 0u; po < model.npop; po++){
		const auto &pop = model.pop[po];
		for(auto i = 0u; i < pop.term.size(); i++){
			const auto &te = pop.term[i];
			PopRef pr; pr.po = po; pr.index = i;
			if(po < model.npop){	
				model.species[pop.p].comp_gl[te.c].pop_ref.push_back(pr);
				model.species[pop.p].comp_gl[te.c].pop_ref_simp.push_back(po);
			}
			else{
				model.species[pop.p].comp_gl[te.c].pop_ref_derive.push_back(pr);
			}
		}
	}
}

	
/// Simplifies equations as much as possible
void Input::further_simplify_equations(unsigned int per_start, unsigned int per_end)
{
	if(simplify_eqn == false) return; 
	
	auto first = true;
	
	bool flag_global;
	do{
		flag_global = false;
			
		// If a reparameterised parameter is used and it is constant then substitutes 
		for(auto e = 0u; e < model.eqn.size(); e++){
			if(first) percentage(per_start+double((per_end-per_start))*e/model.eqn.size(),100,sup);
			auto &eq = model.eqn[e];
		
			auto flag = false;
			for(auto &ca : eq.calcu){
				//if(ca.op == ADD && ca.item.size() <= 1) flag = true;
				
				for(auto &it : ca.item){
					if(it.type == PARAMETER){
						const auto &pr = eq.param_ref[it.num];
						
						auto &par = model.param[pr.th];
						if(par.variety == REPARAM_PARAM){
							const auto &eqn = model.eqn[par.get_eq_ref(pr.index)];
							
							auto num = eqn.is_num();
							if(num != UNSET){
								it.type = NUMERIC;
								it.num = model.constant.add(num);
								
								auto &er = par.element_ref[pr.index];
								er.cons = true;
								er.index = it.num;
								flag = true;
							}
						}
					}
				}
			}
			
			if(flag == true){
				eq.simplify_calc(eq.calcu);
				flag_global = true;
			}
		}
		first = false;
	}while(flag_global == true);
}


/// Gets information about optimisation
void Input::get_optimise(Details &details)
{
	auto optimise = get_tag_value("optimise");
	if(optimise == "") optimise = "auto";
	details.optimise = Optimise(option_error("optimise",optimise,{"speed","memory","auto"},{ SPEED, MEMORY, AUTO_OPTIMISE}));
}


/// Gets information about optimisation
void Input::get_compress(Details &details)
{
	auto compress = get_tag_value("compress");
	if(compress == "") compress = "auto";
	//if(compress == "") compress = "always";
	//if(compress == "") compress = "never";
	if(com_op) compress = "never";

	details.compress = Compress(option_error("compress",compress,{"always","never","auto"},{ ALWAYS_COMPRESS, NEVER_COMPRESS, AUTO_COMPRESS}));
}


/// Determines if file is encoded
bool Input::get_encode()
{
	auto enc = false;
	auto encode = toLower(get_tag_value("compress")); 
	
	if(encode != ""){
		if(encode == "true") enc = true;
		else{
			if(encode != "false"){
				alert_import("The tag 'compress' can only takes the values 'true' or 'false'.");
			}
		}
	}
	
	return enc;
}
