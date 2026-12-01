/// Routines related to simuation studies within BICI (tornado plots and parameter scans)

#include <string>
#include <sstream>
#include <iostream>
#include <fstream>
#include <cmath> 
#include <algorithm> 
 
using namespace std;

#include "sim_study.hh"
#include "simulate.hh"
#include "data_sim.hh"
#include "utils.hh"

#ifndef MAC
#include <filesystem>
#endif

SimStudy::SimStudy()
{
}


/// Sets the parameter name
void SimStudyParam::set_param(string value, string ta, string wa)
{
	wa += "the value '"+value+"' for '"+ta+"' "; 
	
	if(begin_str(value,"$")){
		value = value.substr(1);
		data_param = true;
	}
	
	if(value == "") run_error(wa+"is not valid.");
			
	name = value;
}


/// Sets the parameter range
void SimStudyParam::set_range(string value, string ta, string wa)
{
	wa += "the value '"+value+"' for '"+ta+"' "; 
	
	auto spl3 = split(value,',');
				
	auto fl = false;
	if(spl3.size() != 2) fl = true;
	else{
		min = number(spl3[0]);
		max = number(spl3[1]);
		if(min == UNSET || max == UNSET) fl = true;
	}
	
	if(fl){
		run_error(wa+"is not valid.");
	}
}


/// Sets the parameter values
void SimStudyParam::set_values(string value, string ta, string wa)
{
	if(values.size() != 0){
		run_error(wa+"the '"+ta+"' option can only be specified once");
	}
	
	wa += "the value '"+value+"' for '"+ta+"' "; 
	
	auto spl3 = split(value,',');
	
	for(auto k = 0u; k < spl3.size(); k++){
		auto num = number(spl3[k]);
		if(num == UNSET) run_error(wa+"is not a number.");
		values.push_back(num);
	}
}


/// Sets the parameter values
void SimStudyParam::set_log(string value, string ta, string wa)
{
	wa += "the value '"+value+"' for '"+ta+"' "; 
	
	if(value == "true") log_on = true;
	else{
		if(value == "false") log_on = false;
		else{
			run_error(wa+"is not valid.");
		}
	}
}


/// Sets the number of values
void SimStudyParam::set_n(string value, string ta, string wa)
{			
	wa += "the value '"+value+"' for '"+ta+"' "; 

	auto num = number(value);
	if(num == UNSET) run_error(wa+"is not valid.");
	if(num <= 0) run_error(wa+"must be positive.");
	if((unsigned int) num != num) run_error(wa+"must be an integer.");

	n = (unsigned int) num;
}


/// Initialises the values to be simulated
void SimStudyParam::initialise(string suf, string wa)
{				
	if(name == "") run_error(wa+"a value for 'param"+suf+"' must be set.");
		
	if(values.size() > 0){
		if(min != UNSET || max != UNSET){
			run_error(wa+" 'range"+suf+"' and 'values"+suf+"' cannot both be set.");
		}
		
		n = values.size()-1;
			
		for(auto i = 0u; i <= n; i++){
			value_sim.push_back(values[i]);
		}
	}
	else{
		if(min == UNSET || max == UNSET){
			run_error(wa+"a value for 'range"+suf+"' must be set.");
		}
	
		if(min >= max) run_error(wa+"for 'range"+suf+"' the minimum must be smaller than the maximum.");
	
		if(log_on){
			if(min <= 0) run_error(wa+"for 'range"+suf+"' the minimum must be positive when log is used.");
		}

		for(auto i = 0u; i <= n; i++){
			if(log_on){
				value_sim.push_back(exp(log(min)+(log(max)-log(min))*double(i)/n));	
			}
			else{
				value_sim.push_back(min+(max-min)*double(i)/n);
			}
		}
	}
}

				
/// Loads up a specification file
SpecInfo SimStudy::load_spec_info(SpecInfoType type, string spec_file, string file, int argc, char** argv)
{
	ifstream fin(spec_file);
	if(!fin) alert_input("File '"+spec_file+"' could not be loaded");
	
	vector <string> lines;
	
	string line;
	do{
		getline(fin,line);
		remove_cr(line);
		line = trim_with_tab(line);
		if(line != "") lines.push_back(line);
		if(fin.eof()) break;
	}while(true);
		
	SpecInfo si;
	si.type = type;
	
	// Works out the execution command
	string command = "";
	string desc = "";
	for(auto i = 0; i < argc; i++){
		string st = argv[i];
		if(i != 0) command += " ";
		command += st;
	}
	
	if(!end_str(file,".bici")) run_error("The file does not end in '.bici'");

	desc += "_model["+find_filename(file)+"]"; 
	desc += "_spec["+find_filename(spec_file)+"]"; 
	
	auto root = find_root(file);
	
	si.command = command;
	
	si.spec_file = spec_file;
	
	string wa = "In the specification file, ";
	
	for(auto i = 0u; i < lines.size(); i++){
		auto li = lines[i];
		if(li != ""){
			auto j = 0u; 
			while(j < li.length() && li.substr(j,1) != "=") j++;
			
			if(j == li.length()){
				run_error(wa+"the line '"+li+"' should contain an '=' sign.");
			}
			
			auto ta = trim_with_tab(li.substr(0,j));
			
			auto value = trim_with_tab(remove_quote(li.substr(j+1)));
			
			vector <string> content_str;
			if(value == "\"[["){   // Content over multiple lines
				value = "";
				
				auto ii = i; while(ii < lines.size() && lines[ii] != "]]\"") ii++;
				if(ii == lines.size()){
					run_error(wa+"the line '"+li+"' is not terminates with ']]\"'.");
				}
				
				for(auto k = i+1; k < ii; k++){
					content_str.push_back(trim_with_tab(lines[k]));
				}
				i = ii;
			}
			else{
				SpecInfoTag tag;
				tag.ta = ta;
				tag.value = value;
				
				si.tag_info.push_back(tag);
			}
			
			auto done = false;
					
			{ // param definitions
				if(ta == "param"){
					done = true;
					if(type != SCAN_PLOT) run_error(wa+"the 'param' option should only be specified for scan plots");
					si.param.set_param(value,ta,wa);
				}
				
				if(ta == "range"){
					done = true;
					if(type != SCAN_PLOT) run_error(wa+"the 'range' option should only be specified for scan plots");
					si.param.set_range(value,ta,wa);
				}
				
				if(ta == "values"){
					done = true;
					if(type != SCAN_PLOT) run_error(wa+"the 'values' option should only be specified for scan plots");
					si.param.set_values(value,ta,wa);
				}
				
				if(ta == "log"){
					done = true;
					if(type != SCAN_PLOT) run_error(wa+"the 'log' option should only be specified for scan plots");
					si.param.set_log(value,ta,wa);
				}
			
				if(ta == "n"){
					done = true;
					if(type != SCAN_PLOT && type != TORNADO_PLOT) run_error(wa+"the 'n' option should only be specified for scan plots");
					si.param.set_n(value,ta,wa);
				}
			}
				
			{ // param_x definitions
				if(ta == "param_x"){
					done = true;
					if(type != SCAN2D_PLOT) run_error(wa+"the 'param_x' option should only be specified for scan2d plots");
					si.param_x.set_param(value,ta,wa);
				}
				
				if(ta == "range_x"){
					done = true;
					if(type != SCAN2D_PLOT) run_error(wa+"the 'range_x' option should only be specified for scan plots");
					si.param_x.set_range(value,ta,wa);
				}
				
				if(ta == "values_x"){
					done = true;
					if(type != SCAN2D_PLOT) run_error(wa+"the 'values_x' option should only be specified for scan plots");
					si.param_x.set_values(value,ta,wa);
				}
				
				if(ta == "log_x"){
					done = true;
					if(type != SCAN2D_PLOT) run_error(wa+"the 'log_x' option should only be specified for scan plots");
					si.param_x.set_log(value,ta,wa);
				}
			
				if(ta == "n_x"){
					done = true;
					if(type != SCAN2D_PLOT) run_error(wa+"the 'n_x' option should only be specified for scan plots");
					si.param_x.set_n(value,ta,wa);
				}
			} 
			
			{ // param_y definitions
				if(ta == "param_y"){
					done = true;
					if(type != SCAN2D_PLOT) run_error(wa+"the 'param_y' option should only be specified for scan2d plots");
					si.param_y.set_param(value,ta,wa);
				}
				
				if(ta == "range_y"){
					done = true;
					if(type != SCAN2D_PLOT) run_error(wa+"the 'range_y' option should only be specified for scan plots");
					si.param_y.set_range(value,ta,wa);
				}
				
				if(ta == "values_y"){
					done = true;
					if(type != SCAN2D_PLOT) run_error(wa+"the 'values_y' option should only be specified for scan plots");
					si.param_y.set_values(value,ta,wa);
				}
				
				if(ta == "log_y"){
					done = true;
					if(type != SCAN2D_PLOT) run_error(wa+"the 'log_y' option should only be specified for scan plots");
					si.param_y.set_log(value,ta,wa);
				}
			
				if(ta == "n_y"){
					done = true;
					if(type != SCAN2D_PLOT) run_error(wa+"the 'n_y' option should only be specified for scan plots");
					si.param_y.set_n(value,ta,wa);
				}
			} 
			
			if(ta == "rep"){
				done = true;
				if(type != SCAN_PLOT) run_error(wa+"the 'rep' option should only be specified for scan plots");
				auto num = number(value);
				if(num == UNSET || num <= 0 || (unsigned int) num != num){
					run_error(wa+"the 'rep' option must be a positive integer.");
				}
		
				si.rep_num = (unsigned int) num;
			}
			
			if(ta == "rep-mean-uncertainty"){
				done = true;
				if(type != SCAN_PLOT) run_error(wa+"the 'rep' option should only be specified for scan plots");
				
				if(value == "true") si.rep_mean_uncertainty = true;
				else{
					if(value == "false") si.rep_mean_uncertainty = false;
					else{
						run_error(wa+"the value '"+value+"' for 'rep-mean-uncertainty' is not valid.");
					}
				}
			}
			
			if(ta == "para"){
				done = true;
				if(value == "true") si.para = true;
				else{
					if(value == "false") si.para = false;
					else{
						run_error(wa+"the value '"+value+"' for 'para' is not valid.");
					}
				}
			}	
					
			if(ta == "no-sort"){
				done = true;
				if(value == "true") si.no_sort = true;
				else{
					if(value == "false") si.no_sort = false;
					else{
						run_error(wa+"the value '"+value+"' for 'no_sort' is not valid.");
					}
				}
			}
			
			if(ta == "stop-extinction"){
				done = true;
				si.extinct_info = load_extinction(value);
			}
			
			if(ta == "output-dir"){
				done = true;
				si.output_dir = value;
				
				check_output_dir(value);
			}
			
			if(ta == "data-sim"){
				done = true;
				if(value != "") content_str.push_back(value);
				si.data_sim = content_str;
			}
			
			if(!done){
				run_error(wa+"on line '"+li+"' the tag '"+ta+"' is not understood.");
			}		
		}
	}
	
	si.report_name = "report"+desc+".pdf";
	
	if(si.rep_mean_uncertainty == true){
		if(si.rep_num == 1){
			run_error(wa+"the number of replicates 'rep' must be greater than 1 if 'rep-mean-uncertainty' is set to true.");
		}
	}
	
	switch(type){
	case TORNADO_PLOT:
		if(si.output_dir == "") si.output_dir = root+"tornado"+desc;
		break;
		
	case SCAN_PLOT:
		if(si.output_dir == "") si.output_dir = root+"scan"+desc;
		si.param.initialise("",wa);
		break;
		
	case SCAN2D_PLOT:
		if(si.output_dir == "") si.output_dir = root+"scan2d"+desc;
		si.param_x.initialise("_x",wa);
		si.param_y.initialise("_y",wa);
		break;
	}
	
	si.script_name = si.output_dir+"/script.sh";
	
	return si;
}


/// Deletes any exisiting files or observation parameters
void SimStudy::delete_files(const Model &model, Output &output, string out_dir, string run_dir, string op_dir, string spec_file)
{
	// Removes any observation model parameters
	for(const auto &par : model.param){
		if(par.mod_param == OBS_MOD_PARAM){
			output.delete_command(par.name,par.line_num,false);
		}
	}

	// Removes any existing data 
	for(auto p = 0u; p < model.nspecies; p++){
		for(const auto &so : model.species[p].source){
			output.delete_command(so.name,so.line_num,false);
		}
	}
	
	output.ensure_directory(out_dir);
	output.ensure_directory(run_dir);
	output.ensure_directory(op_dir);
	
	// Copies spec_file into output directory
	ifstream fin(spec_file);
	if(!fin) alert_input("File '"+spec_file+"' could not be loaded");
	
	ofstream fout(out_dir+"/spec_file.txt");

	string line;
	do{
		getline(fin,line);
		remove_cr(line);
		line = trim_with_tab(line);
		fout << line << endl;
		if(fin.eof()) break;
	}while(true);
}

		
/// Sets up a tornado run
void SimStudy::tornado_setup(string spec_file, ExtFactor ext_factor, string file, int argc, char** argv) 
{
	auto nc = num_core();
	if(nc != 1) run_error("Setup requires only one core");
	
	if(!end_str(file,".bici")) run_error("The file does not end in '.bici'");
	
	auto si = load_spec_info(TORNADO_PLOT,spec_file,file,argc,argv);
	
	auto out_dir = si.output_dir+"/";
	auto run_dir = out_dir+"run/";
	auto op_dir = out_dir+"op/";
	
	auto ncore_inf = 1u;
	
	auto sim_study_run = get_sim_study_run(si,run_dir,si.data_sim);

	{                                        // Removes data and copies into run_dir
		Model model(INF,ext_factor,true); 
		Mpi mpi(UNSET,model);   
		Output output(model,mpi);  
		Input input(model,file,UNSET,mpi,true);   // Imports information from input into model

		if(input.datadir != "") alert_input("Tornado can currently only be run on BICI-script with embedded files (i.e. no separate data directory).");
	
		output.init(input);

		const auto &det = model.details;
		
		ncore_inf = det.nchain/det.num_per_core;
			
		delete_files(model,output,out_dir,run_dir,op_dir,spec_file);
		
		for(auto r = 0u; r < sim_study_run.size(); r++){
			output.copy(sim_study_run[r].file);
		}
	}

	run_sim_data(si,op_dir,sim_study_run,ncore_inf,ext_factor,file,"tornado-res",spec_file);
}


/// Gets a list of files for replicates
vector <SimStudyRun> SimStudy::get_sim_study_run(const SpecInfo &si, string run_dir, const vector <string> &data_sim_lines) const
{
	auto n = 0u;
	vector <double> value, value_x, value_y;
	
	auto rep_num = si.rep_num;
	
	switch(si.type){
	case TORNADO_PLOT:
		n = si.param.n;
		for(auto i = 0u; i < n; i++){
			value.push_back(UNSET);
			value_x.push_back(UNSET);
			value_y.push_back(UNSET);
		}
		break;
	
	case SCAN_PLOT:
		n = si.param.n+1;
		for(auto i = 0u; i < n; i++){
			value.push_back(si.param.value_sim[i]);
			value_x.push_back(UNSET);
			value_y.push_back(UNSET);
		}
		break;
		
	case SCAN2D_PLOT:
		{
			auto X = si.param_x.n+1;
			auto Y = si.param_y.n+1;
			n = X*Y;
			for(auto i = 0u; i < n; i++){
				value.push_back(UNSET);
				value_x.push_back(si.param_x.value_sim[i%X]);
				value_y.push_back(si.param_y.value_sim[i/X]);
			}
		}
		break;
	}
	
	vector <SimStudyRun> sim_study_run;
	for(auto r = 0u; r < n; r++){
		for(auto rep = 0u; rep < rep_num; rep++){
			SimStudyRun vr; 
			vr.file = run_dir+"Run_"+tstr(r*rep_num+rep+1)+".bici";
			vr.data_sim_lines = data_sim_lines;
			
			vr.value = value[r];
			vr.value_x = value_x[r];
			vr.value_y = value_y[r];
			vr.rep = rep;
			vr.success = false;
			vr.term = false;
			vr.completed = false;
			
			sim_study_run.push_back(vr);
		}
	}
	
	return sim_study_run;
}

	
/// Runs simulations and generates data
void SimStudy::run_sim_data(const SpecInfo &si, string op_dir, vector <SimStudyRun> &sim_study_run, unsigned int ncore_inf, ExtFactor ext_factor, string file, string com, string spec_file) const
{
	percentage_start(RUN_PER);
	
	auto nunsuc = 0u;
	auto loop_max = 100u;
	
	for(auto r = 0u; r < sim_study_run.size(); r++){  
		percentage(r,sim_study_run.size());
		
		auto &vr = sim_study_run[r]; 
		
		auto fi = vr.file;
	
		auto success = false;
		
		{   // Simulates state
			Model model(SIM,ext_factor,true); 
			Mpi mpi(UNSET,model);   
			Output output(model,mpi,true);    
			Input input(model,fi,r,mpi,true);  
			output.init(input);
	
			Simulate simu(model,output,mpi,true);
			auto loop = 0u;
			do{
				simu.run();
				if(!simu.extinction_criterion(si.extinct_info)) break;
				output.clear();
				loop++;
			}while(loop < loop_max);
			if(loop == loop_max){
				if(si.type ==  TORNADO_PLOT){
					run_error("Could not satisfy 'stop-extinction' criterion within "+tstr(loop_max)+" simulations from the model.");
				}
				else nunsuc++;
			}
			else{
				success = true;
			}
			
			vr.success = success;
			
			output.end(fi,UNSET);
		}
		
		if(success){ // Generates data
			Model model(DATA_SIM,ext_factor,true); 
			Mpi mpi(UNSET,model);   
			Output output(model,mpi,true);    
			Input input(model,fi,r,mpi,true);  
			output.init(input);
		
			DataSim data_sim(model,output,true);
			bool replace_data = false;
			for(auto &ds : vr.data_sim_lines){
				data_sim.run(ds,1,replace_data);
			}
		
			data_sim.add_param_val_prior();
		
			output.end(fi,UNSET);
		}
	}
	percentage_end();
	
	if(nunsuc > 0){
		if(nunsuc == sim_study_run.size()){
			run_error("None of the runs could satisfy the 'stop-extinction' criterion within "+tstr(loop_max)+" simulations from the model.");
		}
		else{
			display_warning(tstr(nunsuc)+" / "+tstr(sim_study_run.size())+" of runs couldn't satisfy the 'stop-extinction' criterion within "+tstr(loop_max)+" simulations from the model.");
		}
	}
	
	string code = "./bici-para";
#ifdef WINDOWS
	code = "./bici-core.exe";
#endif
	
	{  // Outputs a table providing information about different runs 
		auto file = si.output_dir+"/run/info.csv";
		ofstream fout(file);
		check_open(fout,file);
		
		fout << "Run";
		switch(si.type){
		case SCAN_PLOT: fout << "," << si.param.name; break;
		case SCAN2D_PLOT: fout << "," << si.param_x.name << "," << si.param_y.name; break;
		case TORNADO_PLOT: break;
		}
		fout << ",success" << endl;
		
		for(auto r = 0u; r < sim_study_run.size(); r++){
			const auto &vr = sim_study_run[r];
			
			fout << r;
			switch(si.type){
			case SCAN_PLOT: fout << "," << vr.value; break;
			case SCAN2D_PLOT: fout << "," << vr.value_x << "," << vr.value_y; break;
			case TORNADO_PLOT: break;
			}
			if(vr.success) fout << ",yes" << endl;
			else fout << ",no" << endl;
		}
	}
	
	ofstream fout(si.script_name);		
	check_open(fout,si.script_name);
	
	for(auto r = 0u; r < sim_study_run.size(); r++){
		const auto &vr = sim_study_run[r];
		if(vr.success){
			auto fi = vr.file; 
			
			fout << "echo ''" << endl;
			fout << "echo ''" << endl;
			fout << "echo 'Run " << fi << "'" << endl;
			if(si.para) fout << "nohup ";
			if(ncore_inf > 1) fout << "mpirun -n " << ncore_inf << " "; 

			fout << code << " \"" << fi << "\" -seed=" << r << " inf";
			if(si.para) fout << " > " << op_dir << "inf_" << r << ".txt 2>&1&";
			fout << endl << endl;
		}
	}
	
	fout << "echo ''" << endl;

	if(si.para){
		fout << "echo \"WHEN INFERENCE COMPLETE: " << code << " '" << file << "' " << com << " '" << spec_file << "'\"" << endl;
	}		
	else{
		fout << code << " '" << file << "' " << com << " '" << spec_file << "'" << endl;
	}
	
	cout << endl;

#ifdef WINDOWS
#else
	cout << "MAKE EXECUTABLE: chmod +x \"" << si.script_name << "\"" << endl;
#endif

	cout << "RUN SCRIPT: \"" << si.script_name << "\"" <<  endl; 
}


/// Used to order proposal speeds
bool Stat_ord (const Stat &st1, const Stat &st2)                      
{ return (st1.mean < st2.mean); };  



/// Combines together replicates 
void SimStudy::combine_rep(vector <SimStudyRun> &sim_study_run, unsigned int rep_num, bool rep_mean_uncertainty) const 
{
	vector <SimStudyRun> sim_study_run_new;
	
	auto num = sim_study_run.size()/rep_num;
	for(auto i = 0u; i < num; i++){
		auto vr = sim_study_run[i*rep_num];
		
		auto te = false;
		
		for(auto r = 0u; r < rep_num; r++){
			auto k = i*rep_num+r;
			if(!sim_study_run[k].completed) te = true;
		}
		
		if(te){
			Table tab;
			vr.tab = tab;
			vr.completed = false;
		}
		else{
			auto tab = vr.tab;
			for(auto ro = 0u; ro < tab.nrow; ro++){
			if(rep_mean_uncertainty){
					auto av = 0.0, av2 = 0.0;
					for(auto r = 0u; r < rep_num; r++){
						auto k = i*rep_num+r;
						auto val = number(sim_study_run[k].tab.ele[ro][1]);
						av += val;
						av2 += val*val;
					}
					auto mean = av/rep_num;
					auto sd = sqrt(av2/rep_num - mean*mean);
					tab.ele[ro][1] = tstr(mean);
					tab.ele[ro][3] = tstr(mean-2*sd);
					tab.ele[ro][4] = tstr(mean+2*sd);
				}
				else{
					for(auto c = 1u; c < tab.ncol; c++){
						auto av = 0.0;
						auto na = 0u;
						for(auto r = 0u; r < rep_num; r++){
							auto k = i*rep_num+r;
							const auto &tabr = sim_study_run[k].tab;
							if(tabr.ele[ro][c] == "NA") na++;
							else av += number(tabr.ele[ro][c]);
						}
						if(na == rep_num) tab.ele[ro][c] = "NA";
						else{
							if(na > 0) emsg("Mixture of NA");
							tab.ele[ro][c] = tstr(av/rep_num); 
						}
					}
				}
			}
			
			vr.tab = tab;		
			vr.completed = true;
		}
		sim_study_run_new.push_back(vr);
	}		

	sim_study_run = sim_study_run_new;
}


/// Makes sure each table has the same row (otherwise missing data could cause different sizes) 
void SimStudy::consistent_row(vector <SimStudyRun> &sim_study_run) const
{
	vector <string> row_sel;
 
	for(const auto &vr : sim_study_run){
		const auto &ta = vr.tab;
		if(ta.nrow > row_sel.size()){
			row_sel.clear();
			for(const auto &row : ta.ele) row_sel.push_back(row[0]);
		}
	}
	
	auto N = row_sel.size();

	for(auto &vr : sim_study_run){
		const auto &ta = vr.tab;
		auto ta_new = ta;
		ta_new.ele.clear();
		ta_new.ele.resize(N);
		
		for(auto r = 0u; r < ta.nrow; r++){
			auto j = find_in(row_sel,ta.ele[r][0]);
			if(j == UNSET) emsg("Cannot find row"); 
			ta_new.ele[j] = ta.ele[r];
		}
		
		for(auto r = 0u; r < N; r++){
			if(ta_new.ele[r].size() == 0){
				ta_new.ele[r].push_back(row_sel[r]);
				for(auto c = 1u; c < ta.ncol; c++) ta_new.ele[r].push_back("NA");
			}
		}
		
		vr.tab = ta_new;
	}
}


/// Accounts for unset value
string SimStudy::us(double val) const
{
	if(val == UNSET) return "NA";
	return tstr(val);
}	
	
/// Adds a line to a graph
void Graph::add_point(const Table &tab, unsigned int xcol, unsigned int ycol, unsigned int lw, PointType point_type, string col, string key, unsigned int filt_col, double filter_val)
{
	GraphElement ge;
	ge.type = POINT_GT;
	ge.xcol = xcol;
	ge.ycol = ycol;
	ge.lw = lw;
	ge.line_type = SOLID_LINE;
	ge.point_type = point_type;
	ge.col = col;
	ge.key = key;
	
	auto ge_vert = ge;
	ge_vert.type = VERT_LINE_GT;
	
	for(auto r = 0u; r < tab.nrow; r++){
		auto allow = true;
		if(filt_col != UNSET){
			auto d = number(tab.ele[r][filt_col-1]) - filter_val;
			if(d*d > TINY) allow = false;
		}
		
		if(allow){
			auto xel = tab.ele[r][xcol-1];
			auto yel = tab.ele[r][ycol-1]; 
			
			if(xel != "NA" && yel != "NA"){
				GraphPos gp;
				gp.x = number(xel);
				gp.y = number(yel);
				gp.min = UNSET;
				gp.max = UNSET;
				ge.pos.push_back(gp);
			}
			else{
				if(xel != "NA"){
					GraphPos gp;
					gp.x = number(xel);
					gp.y = UNSET;
					gp.min = UNSET;
					gp.max = UNSET;
					ge_vert.pos.push_back(gp);
				}
			}
		}
	}
	
	ele.push_back(ge);
	
	if(ge_vert.pos.size() > 0){
		ele.push_back(ge_vert);
	}
}


/// Adds a line to a graph
void Graph::add_line(const Table &tab, unsigned int xcol, unsigned int ycol, unsigned int lw, LineType line_type, string col, string key, unsigned int filt_col, double filter_val)
{
	GraphElement ge;
	ge.type = LINE_GT;
	ge.xcol = xcol;
	ge.ycol = ycol;
	ge.lw = lw;
	ge.line_type = line_type;
	ge.point_type = CROSS_PT; 
	ge.col = col;
	ge.key = key;
	
	for(auto r = 0u; r < tab.nrow; r++){
		auto allow = true;
		if(filt_col != UNSET){
			auto d = number(tab.ele[r][filt_col-1]) - filter_val;
			if(d*d > TINY) allow = false;
		}
		
		if(allow){
			auto xel = tab.ele[r][xcol-1];
			auto yel = tab.ele[r][ycol-1];
			if(xel != "NA" && yel != "NA"){ 
				GraphPos gp;
				gp.x = number(xel);
				gp.y = number(yel);
				gp.min = UNSET;
				gp.max = UNSET;
				ge.pos.push_back(gp);
			}
		}
	}
	
	if(ge.pos.size() > 1){
		ele.push_back(ge);
	}
}


/// Adds a line to a graph
void Graph::add_uncertain_line(const Table &tab, unsigned int x_col, unsigned int sd_col, unsigned int mean_col, unsigned int lw, LineType line_type, string col, string key, unsigned int filt_col, double filter_val, bool add_vert)
{
	GraphElement ge;
	ge.type = LINE_GT;
	ge.xcol = x_col;
	ge.ycol = UNSET;
	ge.lw = lw;
	ge.line_type = line_type;
	ge.point_type = CROSS_PT; 
	ge.col = col;
	ge.key = key;

	auto ge_vert = ge;
	ge_vert.type = VERT_LINE_GT;
	
	for(auto r = 0u; r < tab.nrow; r++){
		auto allow = true;
		if(filt_col != UNSET){
			auto d = number(tab.ele[r][filt_col-1]) - filter_val;
			if(d*d > TINY) allow = false;
		}
		
		if(allow){
			auto xel = tab.ele[r][x_col-1];
			auto sdel = tab.ele[r][sd_col-1];
			auto mel = tab.ele[r][mean_col-1];
			
			if(xel != "NA" && sdel != "NA" && mel != "NA"){ 
				GraphPos gp;
				gp.x = number(xel);
				gp.y = number(sdel)/number(mel);
				gp.min = UNSET;
				gp.max = UNSET;
				ge.pos.push_back(gp);
			}
			else{
				if(xel != "NA"){
					GraphPos gp;
					gp.x = number(xel);
					gp.y = UNSET;
					gp.min = UNSET;
					gp.max = UNSET;
					ge_vert.pos.push_back(gp);
				}
			}
		}
	}
	
	if(ge.pos.size() > 1){
		ele.push_back(ge);
	}
	
	if(ge_vert.pos.size() > 0 && add_vert){
		ele.push_back(ge_vert);
	}
}


/// Adds a line to a graph
void Graph::add_const_line(double x1, double x2, double val, unsigned int lw, LineType line_type, string col, string key)
{
	GraphElement ge;
	ge.type = LINE_GT;
	ge.xcol = UNSET;
	ge.ycol = UNSET;
	ge.lw = lw;
	ge.line_type = line_type;
	ge.point_type = CROSS_PT; 
	ge.col = col;
	ge.key = key;
	
	GraphPos gp;
	gp.x = x1;
	gp.y = val;
	gp.min = UNSET;
	gp.max = UNSET;
	ge.pos.push_back(gp);

	gp.x = x2;
	ge.pos.push_back(gp);

	ele.push_back(ge);
}


/// Adds a grid to plot
void Graph::add_grid(const Table &tab, const vector <double> &value_sim_x, const vector <double> &value_sim_y, unsigned int valcol)
{
	if(tab.nrow != value_sim_x.size()*value_sim_y.size()) emsg("table size problem");	
	
	vector <double> grid_value;
	for(auto r = 0u; r < tab.nrow; r++){
		grid_value.push_back(number(tab.ele[r][valcol-1]));
	}		
	
	GraphElement ge;
	ge.type = GRID_GT;
	ge.value_x = value_sim_x;
	ge.value_y = value_sim_y;
	ge.grid_value = grid_value;
	
	ele.push_back(ge);
}


/// Adds a grid to plot showing uncertainty
void Graph::add_grid_uncertain(const Table &tab, const vector <double> &value_sim_x, const vector <double> &value_sim_y, unsigned int sd_col, unsigned int mean_col)
{
	if(tab.nrow != value_sim_x.size()*value_sim_y.size()) emsg("table size problem");	
	
	vector <double> grid_value;
	for(auto r = 0u; r < tab.nrow; r++){
		auto sd = number(tab.ele[r][sd_col-1]);
		auto mean = number(tab.ele[r][mean_col-1]);
		if(sd == UNSET || mean == UNSET)  grid_value.push_back(UNSET);
		else grid_value.push_back(sd/mean);
	}		
	
	GraphElement ge;
	ge.type = GRID_GT;
	ge.value_x = value_sim_x;
	ge.value_y = value_sim_y;
	ge.grid_value = grid_value;
	
	ele.push_back(ge);
}


/// Calculate the z range
void Graph::set_zrange()
{
	zmin = LARGE; zmax = -LARGE;
	for(const auto &el : ele){
		if(el.type == GRID_GT){
			for(const auto &va : el.grid_value){
				if(va != UNSET){
					if(va < zmin) zmin = va;
					if(va > zmax) zmax = va;
				}
			}
		}
	}		
	
	if(zmin > 0 && zmax > 0 && zmin < 0.5*zmax) zmin = 0; // Puts lower bound at zero 
}


/// Adds x errorbar to a graph
void Graph::add_xerror(const Table &tab, unsigned int xcol, unsigned int ycol, unsigned int mincol, unsigned int maxcol, unsigned int lw, LineType line_type, string col, string key)
{
	GraphElement ge;
	ge.type = XERROR_GT;
	ge.xcol = xcol;
	ge.ycol = ycol;
	ge.mincol = mincol;
	ge.maxcol = maxcol;
	ge.lw = lw;
	ge.line_type = line_type;
	ge.point_type = CROSS_PT;
	ge.col = col;
	ge.key = key;
	
	for(auto r = 0u; r < tab.nrow; r++){
		auto xel = tab.ele[r][xcol-1];
		auto yel = tab.ele[r][ycol-1];
		
		if(xel != "NA" && yel != "NA"){		
			GraphPos gp;
			gp.x = number(xel);
			gp.y = number(yel);
			gp.min = number(tab.ele[r][mincol-1]);
			gp.max = number(tab.ele[r][maxcol-1]);
			ge.pos.push_back(gp);
		}
	}

	ele.push_back(ge);
}


/// Adds y errorbar to a graph
void Graph::add_yerror(const Table &tab, unsigned int xcol, unsigned int ycol, unsigned int mincol, unsigned int maxcol, unsigned int lw, LineType line_type, string col, string key, unsigned int filt_col, double filter_val)
{
	GraphElement ge;
	ge.type = YERROR_GT;
	ge.xcol = xcol;
	ge.ycol = ycol;
	ge.mincol = mincol;
	ge.maxcol = maxcol;
	ge.lw = lw;
	ge.line_type = line_type;
	ge.point_type = CROSS_PT;
	ge.col = col;
	ge.key = key;

	for(auto r = 0u; r < tab.nrow; r++){
		auto allow = true;
		if(filt_col != UNSET){
			auto d = number(tab.ele[r][filt_col-1]) - filter_val;
			if(d*d > TINY) allow = false;
		}
		
		if(allow){
			auto xel = tab.ele[r][xcol-1];
			auto yel = tab.ele[r][ycol-1];
		
			if(xel != "NA" && yel != "NA"){		
				GraphPos gp;
				gp.x = number(xel);
				gp.y = number(yel);
				gp.min = number(tab.ele[r][mincol-1]);
				gp.max = number(tab.ele[r][maxcol-1]);
				ge.pos.push_back(gp);
			}
		}
	}

	ele.push_back(ge);
}


/// Tries to apply a log x axis
void Graph::apply_log_x()
{
	double mi = LARGE, ma = -LARGE;
	
	for(const auto &el : ele){
		switch(el.type){
		case POINT_GT: case LINE_GT: case YERROR_GT: case VERT_LINE_GT:
			for(const auto &po : el.pos){
				if(po.x < mi) mi = po.x;
				if(po.x > ma) ma = po.x;
			}
			break;
		
		case XERROR_GT:
			for(const auto &po : el.pos){
				if(po.min < mi) mi = po.min;
				if(po.max > ma) ma = po.max;
			}
			break;
		
		case GRID_GT:
			for(auto x : el.value_x){
				if(x < mi) mi = x;
				if(x > ma) ma = x;
			}
			break;
		}
	}
	
	if(mi != LARGE && mi > 0){	
		log_x = true; xmin = mi; xmax = ma;
	}
}


/// Tries to apply a log y axis
void Graph::apply_log_y()
{
	double mi = LARGE, ma = -LARGE;
	
	for(const auto &el : ele){
		switch(el.type){
		case POINT_GT: case LINE_GT: case XERROR_GT:
			for(const auto &po : el.pos){
				if(po.y < mi) mi = po.y;
				if(po.y > ma) ma = po.y;
			}
			break;
		
		case YERROR_GT:
			for(const auto &po : el.pos){
				if(po.min < mi) mi = po.min;
				if(po.max > ma) ma = po.max;
			}
			break;
		
		case GRID_GT:
			for(auto y : el.value_y){
				if(y < mi) mi = y;
				if(y > ma) ma = y;
			}
			break;
			
		case VERT_LINE_GT:
			break;
		}
	}
	
	if(mi != LARGE && mi > 0){	
		log_y = true; ymin = mi; ymax = ma;
	}
}


/// Converts from number to a string
string SimStudy::num_str(double val) const 
{
	if(val == UNSET) return "";
	return tstr(val);
}
 
 
/// Creates file which can be loaded by BICI interface				
string SimStudy::create_sim_study_file(const vector <Graph> &graph, string dir, const SpecInfo &si) const
{
	stringstream ss;
	ss << "type = ";
	switch(si.type){
	case TORNADO_PLOT: ss << "tornado"; break; 
	case SCAN_PLOT: ss << "scan"; break; 
	case SCAN2D_PLOT: ss << "scan2d"; break; 
	}
	ss << endl;
	ss << "directory = '" << dir << "'" << endl;
	ss << "command = '" << si.command << "'" << endl;
	ss << "file = '" << si.spec_file << "'" << endl;
	ss << "report = '" << si.report_name << "'" << endl;
	for(auto &tag : si.tag_info){
		ss << tag.ta << " = '" << tag.value << "'" << endl;
	}
	ss << "data-sim = " << endl;
	for(auto &li : si.data_sim){
		ss << "  " << li << endl;
	}
	
	ss << "graphs = " << endl;
	for(const auto &gr : graph){
		ss << "  " << gr.section_title << "|" << gr.title << "|" << gr.x_label << "|" << gr.y_label << "|";
		ss << num_str(gr.xmin) << "|" << num_str(gr.xmax) << "|";
		ss << num_str(gr.ymin) << "|" << num_str(gr.ymax) << "|";
		ss << num_str(gr.zmin) << "|" << num_str(gr.zmax) << "|";
		if(gr.log_x) ss << "true|"; 
		else ss << "false|"; 
		if(gr.log_y) ss << "true|"; 
		else ss << "false|"; 
		if(gr.red_grid) ss << "true|"; 
		else ss << "false|"; 
		
		ss << gr.ele.size() << "|";
		for(const auto &el : gr.ele){
			switch(el.type){
			case LINE_GT: ss << "line"; break;
			case POINT_GT: ss << "point"; break;
			case XERROR_GT: ss << "x-error"; break;
			case YERROR_GT: ss << "y-error"; break;
			case GRID_GT: ss << "grid"; break;
			case VERT_LINE_GT: ss << "vert-line"; break;
			}
			ss << "|";
			if(el.type == GRID_GT){
				ss << el.value_x.size() << "|";
				for(auto k = 0u; k < el.value_x.size(); k++){
					ss << el.value_x[k] << "|";
				}
				
				ss << el.value_y.size() << "|";
				for(auto k = 0u; k < el.value_y.size(); k++){
					ss << el.value_y[k] << "|";
				}
				
				for(auto k = 0u; k < el.grid_value.size(); k++){
					auto val = el.grid_value[k];
					if(val != UNSET) ss << val; 
					ss << "|";
				}
			}
			else{
				ss << el.col << "|";
				ss << el.lw << "|";
				switch(el.line_type){
				case SOLID_LINE: ss << "solid"; break;
				case DASH_LINE: ss << "dashed"; break;
				case DOTTED_LINE: ss << "dotted"; break;
				}
				ss << "|";
				switch(el.point_type){
				case CROSS_PT: ss << "cross"; break;
				case PLUS_POINT: ss << "plus"; break;
				}
				ss << "|";
				ss << el.key << "|";
				
				ss << el.pos.size() << "|";
				for(const auto &po : el.pos){
					ss << num_str(po.x) << "|" << num_str(po.y) << "|"; 
					ss << num_str(po.min) << "|" << num_str(po.max) << "|"; 
				}
			}
		}			
		ss << endl;
	}

	return ss.str();
}


/// Creates a graph
Graph SimStudy::create_graph(string sec_title, string title, string x_label, string y_label, double xmin, double xmax, double ymin, double ymax, double zmin, double zmax) const
{
	if(zmin != UNSET){
		if(zmin > 0 && zmax > 0 && zmin < 0.5*zmax) zmin = 0; // Puts lower bound at zero 
	}
	
	Graph graph;
	graph.section_title = sec_title;
	graph.title = title;
	graph.x_label = x_label;
	graph.y_label = y_label;
	graph.xmin = xmin;
	graph.xmax = xmax;
	graph.ymin = ymin;
	graph.ymax = ymax;
	graph.zmin = zmin;
	graph.zmax = zmax;
	
	graph.log_x = false;
	graph.log_y = false;
	
	graph.red_grid = false;
	
	return graph;
}
	
	
/// Gets parameter value
vector <double> SimStudy::get_parameter_values(const vector <string> &param_vec, const SpecInfo &si, const Model &model) const
{
	auto N = param_vec.size();
	vector <double> value(N,UNSET);
	
	// Extracts any parameter from data
	for(auto li : si.data_sim){
		auto len = li.length();
		
		auto i = 0u;
		while(i < len){
			while(i < len && li.substr(i,2) != "<<") i++;
		
			if(i < len){
				auto i_st = i;
				while(i < len && li.substr(i,2) != ">>") i++;
			
				if(i == len) emsg("<< brackets not match");
				
				auto cont = li.substr(i_st+2,i-i_st-2);
			
				auto spl = split(cont,'|');
				if(spl.size() == 3){
					auto k = find_in(param_vec,spl[0]);
					if(k != UNSET){
						if(begin_str(spl[1],"$") && si.param.name == spl[1].substr(1) && si.param.data_param){
							value[k] = 0;
						}
						else{
							value[k] = number(spl[1]);
						}
					}
				}					
			}
		}
	}
	
	for(auto i = 0u; i < N; i++){
		if(value[i] == UNSET){
			value[i] = get_param_value(param_vec[i],model);
		}
	}
	
	return value;
}

	
/// Combines results from a tornado run
void SimStudy::tornado_result(string spec_file, ExtFactor ext_factor, bool no_question, string file, int argc, char** argv)
{
	auto si = load_spec_info(TORNADO_PLOT,spec_file,file,argc,argv);
	
	Model model_base(SIM,ext_factor,no_question);  
	Mpi mpi_base(UNSET,model_base);
	Output op(model_base,mpi_base);      
	Input input(model_base,file,UNSET,mpi_base,true);
	
	auto out_dir = si.output_dir+"/";
	auto run_dir = out_dir+"run/";
	auto op_dir = out_dir+"op/";
	auto res_dir = out_dir+"result/";
	
	if(!op.directory_exist(out_dir)){
		run_error("The directory '"+out_dir+"' does not exist. Has analysis been performed?");
	}
	
	if(!op.directory_exist(run_dir)){
		run_error("The directory '"+run_dir+"' does not exist. Has analysis been performed?");
	}
	
	op.ensure_directory(res_dir);
	
	auto nrun = si.param.n;
	
	auto sim_study_run = get_sim_study_run(si,run_dir,vector<string>());

	check_completed(run_dir,op_dir,sim_study_run,si.para);

	auto R = sim_study_run.size(); 

	auto kk = 0u; while(kk < R && !sim_study_run[kk].completed) kk++;
	if(kk == R) emsg("Could not get any compelted results");
	
	percentage_start(RUN_PER);
	for(auto r = 0u; r < R; r++){
		auto &vr = sim_study_run[r];
		
		percentage(r,sim_study_run.size());
	
		if(vr.completed){
			auto fi = sim_study_run[r].file;
			
			Model model(INF,ext_factor,no_question);  
			Mpi mpi(UNSET,model);
			Output output(model,mpi,true);           
			Input input(model,fi,UNSET,mpi,true);    
			
			{
				const auto &tab = model.inf_param_stats;
				if(tab.heading.size() == 0) run_error("Parameter statistics could not be found. Have you run the script?");
				vr.tab = tab;
			}
			
			{
				const auto &tab = model.inf_pred_acc;
				if(tab.heading.size() > 0){
					vr.pred_acc_stats = tab;
				}
			}
		}
	}

	consistent_row(sim_study_run);

	percentage_end();
	
	vector <Graph> graph_list;
	
	{
		const auto &tab0 = sim_study_run[kk].tab;
		auto N = tab0.nrow;
					
		vector <string> param_vec;
		for(auto i = 0u; i < N; i++){
			param_vec.push_back(tab0.ele[i][0]);
		}
		
		vector <bool> value_unset(N,false);
		
		auto value = get_parameter_values(param_vec,si,model_base);

		vector < vector <Stat> > stat;
		stat.resize(N);
		
		{	
			auto file = res_dir+"ESS.csv";
			ofstream fout(file);
			check_open(fout,file);
			
			fout << "Run";

			for(auto i = 0u; i < N; i++) fout << ",\"" << add_escape_char(tab0.ele[i][0]) << " ESS\"";
			fout << endl;
			
			for(auto r = 0u; r < R; r++){
				const auto &vr = sim_study_run[r];
				
				fout << (r+1);
				if(!vr.completed){
					for(auto i = 0u; i < N; i++){
						Stat st; 
						st.mean = UNSET;
						st.sd = UNSET;
						st.CImin = UNSET;
						st.CImax = UNSET;
						stat[i].push_back(st);
						
						fout << "," << "NA";
					}				
				}
				else{
					const auto &tab = vr.tab;
					for(auto i = 0u; i < N; i++){
						Stat st; 
						st.mean = number(tab.ele[i][1]);
						st.sd = number(tab.ele[i][2]);
						st.CImin = number(tab.ele[i][3]);
						st.CImax = number(tab.ele[i][4]);
						stat[i].push_back(st);
						
						fout << "," << tab.ele[i][5];
					}				
				}
				fout << endl;
			}
		}
		
		{	
			auto file = res_dir+"GR.csv";
			ofstream fout(file);
			check_open(fout,file);
			
			fout << "Run";
			for(auto i = 0u; i < N; i++) fout << ",\"" << add_escape_char(tab0.ele[i][0]) << " GR\"";
			fout << endl;
			
			for(auto r = 0u; r < R; r++){
				const auto &vr = sim_study_run[r];
				
				fout << (r+1);
				if(!vr.completed){
					for(auto i = 0u; i < N; i++) fout << "," << "NA";
				}
				else{
					const auto &tab = sim_study_run[r].tab;
					for(auto i = 0u; i < N; i++) fout << "," << tab.ele[i][6];
				}
				fout << endl;
			}
		}
		
		string tname = "posterior.csv";
		auto file_res = res_dir+tname;
		{	
			ofstream fout(file_res);
			check_open(fout,file_res);
			
			fout << "Sorted Run";
			for(auto i = 0u; i < N; i++){
				auto na = add_escape_char(tab0.ele[i][0]);
				fout << ",\"" << na << " value\"" << ",\"" << na << " (post. mean)\"" << ",\"" << na << " (CI min)\"" << ",\"" << na << " (CI max)\"" << ",\"" << na << " (post. sd)\"";
			}
			fout << endl;
			
			if(!si.no_sort){
				for(auto i = 0u; i < N; i++){
					sort(stat[i].begin(),stat[i].end(),Stat_ord);
				}
			}
	
			for(auto r = 0u; r < R; r++){
				fout << (r+1);
				for(auto i = 0u; i < N; i++){
					fout << ",";
					if(value[i] == UNSET) value_unset[i] = true;
					fout << us(value[i]) << "," << us(stat[i][r].mean) << "," << us(stat[i][r].CImin) << "," << us(stat[i][r].CImax) << "," << us(stat[i][r].sd);
				}
				fout << endl;
			}
		}
		
		auto un_name = "uncertainty.csv";
		{	
			auto file = res_dir+un_name;
			ofstream fout(file);
			check_open(fout,file);
			
			for(auto i = 0u; i < N; i++){
				auto na = add_escape_char(tab0.ele[i][0]);
				if(i != 0) fout << ",";
				fout << "\"" << na << "\"";
			}
			fout << endl;
		
			for(auto i = 0u; i < N; i++){
				if(i != 0) fout << ",";
				
				auto sd_av = 0.0, mean_av = 0.0, n = 0.0;
				for(auto r = 0u; r < R; r++){
					if(stat[i][r].mean != UNSET){
						mean_av += stat[i][r].mean;
						sd_av += stat[i][r].sd;
						n++;
					}
				}
				
				mean_av /= n;
				sd_av /= n;
			
				fout << sd_av/mean_av;
			}		
			fout << endl;
		}
	
	
		auto file_true = res_dir+"true_value.csv";
		{ // Creates lines for true value
			ofstream fout(file_true);
			check_open(fout,file_true);
			
			fout << "y";
			for(auto i = 0u; i < N; i++){
				auto na = add_escape_char(tab0.ele[i][0]);
				fout << ",\"" << na << " value\"";
			}
			fout << endl;
			fout << 0;
			for(auto i = 0u; i < N; i++) fout << "," << us(value[i]);
			fout << endl;
			fout << nrun+1;
			for(auto i = 0u; i < N; i++) fout << "," << us(value[i]);
			fout << endl;
		}
		 
		auto tab = load_table_simp(file_res);
		auto tab_true = load_table_simp(file_true);
		
		for(auto i = 0u; i < N; i++){
			auto name = tab0.ele[i][0];
			
			auto col = 3+5*i;
			
			auto graph = create_graph("","Tornado plot for "+name,name,"",UNSET,UNSET,0,nrun+1,UNSET,UNSET);
			graph.add_point(tab,col,1,4,CROSS_PT,"#000000","",UNSET,UNSET);
			graph.add_xerror(tab,col,1,col+1,col+2,4,SOLID_LINE,"#000000","");
			graph.add_line(tab_true,2+i,1,4,DASH_LINE,"#0000ff","",UNSET,UNSET);
			
			graph_list.push_back(graph);
		}
	}

	{
		auto tab0 = sim_study_run[kk].pred_acc_stats;
		if(tab0.nrow > 0){
			for(auto r = 0u; r < tab0.nrow; r++){
				vector <double> vec;
				for(auto j = 0u; j < R; j++){
					const auto &vr = sim_study_run[r];
					if(vr.completed){
						auto val = number(vr.pred_acc_stats.ele[r][1]);
						if(val == UNSET) emsg("Prediction accuracy not a number");
						vec.push_back(val);
					}
				}
				
				auto stat = get_statistic(vec);
				
				stringstream ss;
				ss << stat.mean << " (" << stat.CImin << " - " << stat.CImax << ")";
				tab0.ele[r][1] = ss.str();
			}
			
			auto tname = "pred_acc.csv";
			
			auto file = res_dir+tname;
			ofstream fout(file);
			check_open(fout,file);
			
			fout << output_table(tab0);
		}
	}

	auto content = create_sim_study_file(graph_list,out_dir,si);
	op.init(input);
	op.create_sim_study(out_dir+"output.bici",content);
	
	cout << endl << "RESULTS: In directory '" << out_dir << "'" << endl;
	cout << endl << "BICI-SCRIPT: Load file '" << out_dir << "output.bici' into the interface to view results." << endl;
}


/// Checks that characters are allowed in the output directory
void SimStudy::check_output_dir(string st) const
{
	string not_allow = "/<>:\"\\|?*=";
	
	for(auto i = 0u; i < st.length(); i++){
		auto ch = st.substr(i,1);
		if(find_in(not_allow,ch) != UNSET){
			run_error("In the output directory '"+st+"' the character '"+ch+"' is not allowed");
		}
	}
}
 

/// Sets up a parameter scan
void SimStudy::scan_setup(string spec_file, ExtFactor ext_factor, string file, int argc, char** argv) 
{
	auto nc = num_core();
	if(nc != 1) run_error("Setup requires only one core");
	
	if(!end_str(file,".bici")) run_error("The file does not end in '.bici'");
	
	auto si = load_spec_info(SCAN_PLOT,spec_file,file,argc,argv);
	
	auto out_dir = si.output_dir+"/";
	auto run_dir = out_dir+"run/";
	auto op_dir = out_dir+"op/";

	auto ncore_inf = 1u;
	
	vector <SimStudyRun> sim_study_run;
	{                                        // Removes data and copies into 
		Model model(INF,ext_factor,true); 
		Mpi mpi(UNSET,model);   
		Output output(model,mpi);    
		Input input(model,file,UNSET,mpi,true);// Imports information from input into model
		
		if(input.datadir != "") alert_input("Scanning can currently only be run on BICI-script with embedded files (i.e. no separate data directory).");
		
		output.init(input);

		check_param(si.param,model); // Checks parameter exists and makes sure values within prior
		
		sim_study_run = get_sim_study_run(si,run_dir,si.data_sim);
	
		const auto &det = model.details;
	
		ncore_inf = det.nchain/det.num_per_core;
	
		delete_files(model,output,out_dir,run_dir,op_dir,spec_file);
	
		for(auto r = 0u; r < sim_study_run.size(); r++){
			auto &ssr = sim_study_run[r];
			
			alter_param(si.param,ssr,ssr.value,output);
			
			output.copy(sim_study_run[r].file);
		}
	}
	
	run_sim_data(si,op_dir,sim_study_run,ncore_inf,ext_factor,file,"scan-res",spec_file);
}


/// Makes sure not all values are zero (otherwise interprets as undefined)
bool SimStudy::is_log(const SpecInfo &si, vector <Stat> &stat) const
{
	if(si.param.log_on == false) return false;
	
	auto fl = false;
	for(auto r = 0u; r < stat.size(); r++){
		if(stat[r].mean <= 0) fl = true;
		if(stat[r].CImin <= 0) fl = true;
		if(stat[r].CImax <= 0) fl = true;
	}
	
	if(fl == true) return false;
	return true;
}


/// Checks if running has been completed
void SimStudy::check_completed(string run_dir, string op_dir, vector <SimStudyRun> &sim_study_run, bool para) const
{
	auto level = UNSET;

	auto R = sim_study_run.size();

	{  // Loads up which run successfully simulated data
		auto file = run_dir+"info.csv";
		auto tab = load_table_simp(file);
		if(tab.nrow != R) emsg("Problem with file '"+file+"'");
		
		for(auto i = 0u; i < R; i++){
			if(tab.ele[i][tab.ncol-1] == "yes") sim_study_run[i].success = true;
		}
	}
	
	if(!para){
		for(auto i = 0u; i < R; i++){
			auto &vr = sim_study_run[i];
			if(vr.success) vr.completed = true;
		}
		return; 
	}

	auto term = false;
	auto finish = false;
	
	vector <string> status; 
	for(auto i = 0u; i < R; i++){
		auto &vr = sim_study_run[i];
		
		if(vr.success){
			auto file = op_dir+"inf_"+tstr(i)+".txt";
			ifstream fin(file);
			if(!fin) run_error("File '"+file+"' could not be loaded");

			string last_line;
			vector <string> lines;
			do{
				string line;
				getline(fin,line);
				last_line = line;
				
				lines.push_back(line);
				if(fin.eof()) break;
				
			}while(true);
			
			if(begin_str(last_line,"Load")){
				if(0 < level) level = 0;
			}
		
			if(begin_str(last_line,"Init.")){
				if(1 < level) level = 1;
			}
			
			if(begin_str(last_line,"Run")){
				if(2 < level) level = 2;
			}
				
			for(auto j = 0u; j+1 < lines.size(); j++){
				if(end_str(lines[j],"ERROR:")){
					last_line = "ERROR: "+lines[j+1];
					vr.term = true;
					term = true;
				}
				
				if(begin_str(lines[j],"Total CPU execution time:")){
					last_line = "Finished: ("+lines[j].substr(25)+")";
					vr.completed = true;
					finish = true;
				}
			}
				
			status.push_back(last_line);
		}
		else{
			status.push_back("Not Run");
		}
	}

	if(level == UNSET){
		if(term){
			cout << "Some runs terminated early (these results are not output)" << endl << endl;
			for(auto i = 0u; i < R; i++){
				const auto &vr = sim_study_run[i];
				if(vr.success){
					if(!vr.completed) cout << (i+1) << " " << status[i] << endl;
				}
			}
		}
		return;
	}
	
	string te;
	switch(level){
	case 0: te = "loading"; break;
	case 1: te = "initialising"; break;
	case 2: te = "running"; break;
	}
	
	cout << "Some runs are still " << te << "..." << endl << endl;
	cout << "PROGRESS:" << endl;
	
	for(auto i = 0u; i < R; i++){
		cout << (i+1) << " " << status[i] << endl;
	}
	
	if(finish){
		cout << "Generating results based on runs currently finished..." << endl << endl;
		return;
	}
	
	run_error("None of the runs have finished. Please try again later");
}


/// Adds a parameter name to a file
void SimStudy::add_param_name(const SpecInfo &si,ofstream &fout) const 
{
	switch(si.type){
	case SCAN_PLOT: 
		fout << ",\"" << si.param.name << " value\"";
		break;
		
	case SCAN2D_PLOT: 
		fout << ",\"" << si.param_x.name << " value\"";
		fout << ",\"" << si.param_y.name << " value\"";
		break;
		
	default:
		break;
	}
}


/// Adds a parameter value to a file
void SimStudy::add_param_value(const SpecInfo &si, const SimStudyRun &ssr, ofstream &fout) const 
{
	switch(si.type){
	case SCAN_PLOT: 
		fout << "," << ssr.value;
		break;
		
	case SCAN2D_PLOT: 
		fout << "," << ssr.value_x;
		fout << "," << ssr.value_y;
		break;
	
	default:
		break;
	}
}


/// Gets the range in value from the table
GraphRange SimStudy::get_table_range(const Table &tab, unsigned int col1, unsigned int col2, unsigned int col3, unsigned int col_true) const
{
	vector <unsigned int> cols;
	cols.push_back(col1);
	cols.push_back(col2);
	cols.push_back(col3);
	if(col_true != UNSET) cols.push_back(col_true);
		
	double min = LARGE, max = -LARGE;
	for(auto r = 0u; r < tab.nrow; r++){
		for(auto c : cols){
			auto el = tab.ele[r][c-1];
			if(el != "NA"){
				auto num = number(el);
				if(num < min) min = num;
				if(num > max) max = num;
			}
		}
	}
	
	GraphRange range;
	range.min = min; range.max = max;
	
	return range;
}


/// Gets the range in value from the table
string SimStudy::get_heading(const Table &tab, unsigned int col) const
{
	return tab.heading[col-1];
}


/// Gets a red shade
string SimStudy::get_red_shade(double f) const 
{
	auto ma = 240.0;	
	stringstream ss; ss << "rgb(" << int(ma) << "," << int(ma*(1-f)) << "," << int(ma*(1-f)) << ")";
	return ss.str();
}
	

/// Gets a blue shade
string SimStudy::get_blue_shade(double f) const 
{
	auto ma = 240.0;	
	stringstream ss; ss << "rgb(" << int(ma*(1-f)) << "," << int(ma*(1-f)) << "," << int(ma) << ")";
	return ss.str();
}


/// Combines results from scan runs
void SimStudy::scan_result(SpecInfoType type, string spec_file, ExtFactor ext_factor, bool no_question, string file, int argc, char** argv)
{
	auto si = load_spec_info(type,spec_file,file,argc,argv);
	
	Model model_base(SIM,ext_factor,no_question);  
	Mpi mpi_base(UNSET,model_base);
	Output op(model_base,mpi_base);      
	Input input(model_base,file,UNSET,mpi_base,true);

	if(!end_str(file,".bici")) run_error("The file does not end in '.bici'");

	auto out_dir = si.output_dir+"/";
	auto op_dir = out_dir+"op/";
	auto run_dir = out_dir+"run/";
	auto res_dir = out_dir+"result/";
	
	if(!op.directory_exist(out_dir)){
		run_error("The directory '"+out_dir+"' does not exist. Has analysis been performed?");
	}
	
	if(!op.directory_exist(run_dir)){
		run_error("The directory '"+run_dir+"' does not exist. Has analysis been performed?");
	}
 
 op.ensure_directory(res_dir);
 
	auto prop = get_param_prop(si.param.name);
	
	auto sim_study_run = get_sim_study_run(si,run_dir,vector<string>());

	check_completed(run_dir,op_dir,sim_study_run,si.para);
	
	percentage_start(RUN_PER);
	for(auto r = 0u; r < sim_study_run.size(); r++){
		auto &vr = sim_study_run[r];
		
		percentage(r,sim_study_run.size());
		
		if(vr.completed){
			auto fi = sim_study_run[r].file;
			
			Model model(INF,ext_factor,no_question);  
			Mpi mpi(UNSET,model);
			Output output(model,mpi,true);           
			Input input(model,fi,UNSET,mpi,true);    
			
			const auto &tab = model.inf_param_stats;
			if(tab.heading.size() == 0) run_error("Parameter statistics could not be found. Have you run the script?");
			
			vr.tab = tab;
		}
	}

	consistent_row(sim_study_run);
	
	combine_rep(sim_study_run,si.rep_num,si.rep_mean_uncertainty);

	percentage_end();
	
	auto R = sim_study_run.size(); 
	
	auto kk = 0u; while(kk < R && !sim_study_run[kk].completed) kk++;
	if(kk == R) emsg("Could not get any compelted results");
	
	const auto &tab0 = sim_study_run[kk].tab;
	auto N = tab0.nrow;
	
	vector <string> param_vec;
	for(auto i = 0u; i < N; i++){
		param_vec.push_back(tab0.ele[i][0]);
	}
	
	auto value = get_parameter_values(param_vec,si,model_base);
	
	vector < vector <Stat> > stat;
	stat.resize(N);

	{	
		auto file = res_dir+"ESS.csv";
		ofstream fout(file);
		check_open(fout,file);
		
		fout << "Run";
		add_param_name(si,fout);
		for(auto i = 0u; i < N; i++) fout << ",\"" << add_escape_char(tab0.ele[i][0]) << " ESS\"";
		fout << endl;
		
		for(auto r = 0u; r < R; r++){
			const auto &vr = sim_study_run[r];
		
			fout << (r+1);
			add_param_value(si,vr,fout);
		
			if(!vr.completed){
				for(auto i = 0u; i < N; i++){
					fout << ",NA";
					Stat st; 
					st.mean = UNSET;
					st.sd = UNSET;
					st.CImin = UNSET;
					st.CImax = UNSET;
					stat[i].push_back(st);
				}
			}
			else{
				const auto &tab = vr.tab;
		
				for(auto i = 0u; i < N; i++){
					Stat st; 
					st.mean = number(tab.ele[i][1]);
					st.sd = number(tab.ele[i][2]);
					st.CImin = number(tab.ele[i][3]);
					st.CImax = number(tab.ele[i][4]);
					stat[i].push_back(st);
					
					fout << "," << tab.ele[i][5];
				}				
			}
			fout << endl;
		}
	}
	
	{	
		auto file = res_dir+"GR.csv";
		ofstream fout(file);
		check_open(fout,file);
		
		fout << "Run";
	
		add_param_name(si,fout);
	
		for(auto i = 0u; i < N; i++) fout << ",\"" << add_escape_char(tab0.ele[i][0]) << " GR\"";
		fout << endl;
		
		for(auto r = 0u; r < R; r++){
			const auto &vr = sim_study_run[r];
			
			fout << (r+1);
			add_param_value(si,sim_study_run[r],fout);
			
			if(!vr.completed){
				for(auto i = 0u; i < N; i++) fout << ",NA";
			}
			else{
				const auto &tab = vr.tab;
	
				for(auto i = 0u; i < N; i++) fout << "," << tab.ele[i][6];
			}
			fout << endl;
		}
	}

	vector <bool> value_unset(N,false);		

	string tname = "posterior.csv";
	auto file_res = res_dir+tname;
	{	
		ofstream fout(file_res);
		check_open(fout,file_res);
		
		fout << "Run";
		add_param_name(si,fout);
		
		for(auto i = 0u; i < N; i++){
			auto na = add_escape_char(tab0.ele[i][0]);
			auto prop2 = get_param_prop(na);
		
			fout << ",\"" << na << " value\"" << ",\"" << na << " (post. mean)\"" << ",\"" << na << " (CI min)\"" << ",\"" << na << " (CI max)\"" << ",\"" << na << " (post. sd)\"";
		}
		fout << endl;

		for(auto r = 0u; r < R; r++){
			const auto &vr = sim_study_run[r];
			fout << (r+1);
			add_param_value(si,vr,fout);
			if(!vr.completed){
				for(auto i = 0u; i < N; i++){
					fout << ",";
					fout << "NA";
					fout << "," << "NA" << "," << "NA" << "," << "NA" << "," << "NA";
				}
			}				
			else{
				for(auto i = 0u; i < N; i++){
					fout << ",";
					
					if(value[i] == UNSET)	value_unset[i] = true;
					fout << us(value[i]); 
				
					fout << "," << us(stat[i][r].mean) << "," << us(stat[i][r].CImin) << "," << us(stat[i][r].CImax) << "," << us(stat[i][r].sd);
				}	
			}
			fout << endl;
		}
	}
	
	auto tab = load_table_simp(file_res);
	
	vector <Graph> graph_list;
	
	switch(type){
	case SCAN_PLOT:
		{ 
			auto namex = si.param.name;
			remove_escape_char(namex);
			auto name_scan = namex;
			if(!si.param.data_param) namex = "True "+namex;
		
			auto sec_title = "Scan plots";	
			for(auto i = 0u; i < N; i++){
				auto namey = tab0.ele[i][0];
				
				auto col = 4+5*i;
				
				auto col_true = UNSET;
				if(name_scan == namey) col_true = 2;
				else{
					if(!value_unset[i]) col_true = col-1;	
				}
				
				{		
					auto graph = create_graph(sec_title,"Parameter "+namey,namex,namey,UNSET,UNSET,UNSET,UNSET,UNSET,UNSET);
					graph.add_point(tab,2,col,4,CROSS_PT,"#000000","",UNSET,UNSET);
					graph.add_yerror(tab,2,col,col+1,col+2,4,SOLID_LINE,"#000000","",UNSET,UNSET);
					if(col_true != UNSET) graph.add_line(tab,2,col_true,4,DASH_LINE,"#0000ff","",UNSET,UNSET);
					
					if(si.param.log_on){
						graph.apply_log_x();
						if(name_scan == namey) graph.apply_log_y();
					}
					
					graph_list.push_back(graph);
				}
			}
			
			sec_title = "Uncertainty plots";	
			for(auto i = 0u; i < N; i++){
				auto namey = tab0.ele[i][0];
				
				auto col = 4+5*i;
				
				auto col_true = UNSET;
				if(name_scan == namey) col_true = 2;
				else{
					if(!value_unset[i]) col_true = col-1;	
				}
				
				if(col_true != UNSET){
					auto graph = create_graph(sec_title,"Parameter "+namey,namex,"CV for "+namey,UNSET,UNSET,UNSET,UNSET,UNSET,UNSET);
					graph.add_uncertain_line(tab,2,col+3,col_true,4,SOLID_LINE,"#ff0000","",UNSET,UNSET,true);
					
					if(si.param.log_on) graph.apply_log_x();
					
					graph_list.push_back(graph);
				}
			}
		}
		break;
		
	case SCAN2D_PLOT:
		{
			auto name_x = si.param_x.name;
			remove_escape_char(name_x);
			auto name_x_bef = name_x;
			if(!si.param_x.data_param) name_x = "True "+name_x;
			const auto &valx = si.param_x.value_sim;
			
			auto name_y = si.param_y.name;
			remove_escape_char(name_y);
			auto name_y_bef = name_y;
			if(!si.param_y.data_param) name_y = "True "+name_y;
			const auto &valy = si.param_y.value_sim;
			
			for(auto i = 0u; i < N; i++){
				auto name_quant = tab0.ele[i][0];
				
				auto col = 4+5*i;
				
				auto col_true = UNSET;
				if(name_x_bef == name_quant) col_true = 2;
				else{
					if(name_y_bef == name_quant) col_true = 3;
					else{
						if(!value_unset[i]) col_true = col-1;	
					}
				}
				
				// Plots uncertainty
				if(col_true != UNSET){
					auto graph = create_graph("Uncertainty in "+name_quant,"CV",name_x,name_y,valx[0],valx[valx.size()-1],valy[0],valy[valy.size()-1],UNSET,UNSET);
					graph.red_grid = true;
					graph.add_grid_uncertain(tab,si.param_x.value_sim,si.param_y.value_sim,col+4,col_true);
					graph.set_zrange();
					if(si.param_x.log_on) graph.apply_log_x();
					if(si.param_y.log_on) graph.apply_log_y();
					
					graph_list.push_back(graph);
					
					{
						auto sec_title = "Uncertainty slice plots for "+name_quant;
						{			 // Plots slices in the x directions
							auto graph = create_graph(sec_title,"CV vs "+name_x,name_x,"CV",UNSET,UNSET,UNSET,UNSET,UNSET,UNSET);
							for(auto k = 0u; k < valy.size(); k++){
								auto f = double(k)/(valy.size()-1);
								auto colour = get_red_shade(f);
								graph.add_uncertain_line(tab,2,col+4,col_true,4,SOLID_LINE,colour,name_y_bef+"="+tstr(valy[k]),3,valy[k],false);
							}
							if(si.param_x.log_on) graph.apply_log_x();
							graph_list.push_back(graph);
						}
						
						{			 // Plots slices in the y directions
							auto graph = create_graph(sec_title,"CV vs "+name_y,name_y,"CV",UNSET,UNSET,UNSET,UNSET,UNSET,UNSET);
							for(auto k = 0u; k < valx.size(); k++){
								auto f = double(k)/(valx.size()-1);
								auto colour = get_red_shade(f);
								graph.add_uncertain_line(tab,3,col+4,col_true,4,SOLID_LINE,colour,name_x_bef+"="+tstr(valx[k]),2,valx[k],false);
							}
							if(si.param_y.log_on) graph.apply_log_x();
							
							graph_list.push_back(graph);
						}
					}
				}

				{
					auto sec_title = "Posterior estimates for "+name_quant;

					auto range = get_table_range(tab,col+1,col+2,col+3,col_true);
					
					if(col_true != UNSET){
						auto graph = create_graph(sec_title,"True value",name_x,name_y,valx[0],valx[valx.size()-1],valy[0],valy[valy.size()-1],range.min,range.max);
						graph.add_grid(tab,si.param_x.value_sim,si.param_y.value_sim,col_true);
						if(si.param_x.log_on) graph.apply_log_x();
						if(si.param_y.log_on) graph.apply_log_y();
					
						graph_list.push_back(graph);
					}
					
					for(auto c = col+1; c < col+4; c++){
						string ti;
						if(c == col+1) ti = "Post. mean";
						if(c == col+2) ti = "CI min";
						if(c == col+3) ti = "CI max";
						
						auto graph = create_graph(sec_title,ti,name_x,name_y,valx[0],valx[valx.size()-1],valy[0],valy[valy.size()-1],range.min,range.max);
						graph.add_grid(tab,si.param_x.value_sim,si.param_y.value_sim,c);
						if(si.param_x.log_on) graph.apply_log_x();
						if(si.param_y.log_on) graph.apply_log_y();
						
						graph_list.push_back(graph);
					}			
				}
			
				{
					auto sec_title = "Posterior slice plots for "+name_quant;
					
					{			 // Plots slices in the x directions
						auto graph = create_graph(sec_title,name_quant+" vs "+name_x,name_x,name_quant,UNSET,UNSET,UNSET,UNSET,UNSET,UNSET);
						for(auto k = 0u; k < valy.size(); k++){
							auto f = double(k)/(valy.size()-1);
							auto colour = get_blue_shade(f);
							graph.add_line(tab,2,col+1,4,SOLID_LINE,colour,name_y_bef+"="+tstr(valy[k]),3,valy[k]);
							
							if(name_quant == name_y_bef){
								graph.add_const_line(valx[0],valx[valx.size()-1],valy[k],4,DASH_LINE,colour,"");
							}							
							else{
								if(name_quant != name_x_bef && !value_unset[i]){
									graph.add_line(tab,2,col,4,DASH_LINE,colour,"",3,valy[k]);
								}
							}
						}
					
						if(name_quant == name_x_bef){
							graph.add_line(tab,2,2,4,DASH_LINE,"#000000","",3,valy[0]);
						}		
						
						if(si.param_x.log_on) graph.apply_log_x();
						if(name_quant == name_x_bef && si.param_x.log_on) graph.apply_log_y();
						if(name_quant == name_y_bef && si.param_y.log_on) graph.apply_log_y();
							
						graph_list.push_back(graph);
					}
					
					{			 // Plots slices in the y directions
						auto graph = create_graph(sec_title,name_quant+" vs "+name_y,name_y,name_quant,UNSET,UNSET,UNSET,UNSET,UNSET,UNSET);
						for(auto k = 0u; k < valx.size(); k++){
							auto f = double(k)/(valx.size()-1);
							auto colour = get_blue_shade(f);
							graph.add_line(tab,3,col+1,4,SOLID_LINE,colour,name_x_bef+"="+tstr(valx[k]),2,valx[k]);
							
							if(name_quant == name_x_bef){
								graph.add_const_line(valy[0],valy[valy.size()-1],valx[k],4,DASH_LINE,colour,"");
							}							
							else{
								if(name_quant != name_y_bef && !value_unset[i]){
									graph.add_line(tab,3,col,4,DASH_LINE,colour,"",2,valx[k]);
								}
							}
						}
						
						if(name_quant == name_y_bef){
							graph.add_line(tab,3,3,4,DASH_LINE,"#000000","",2,valx[0]);
						}		
					
						if(si.param_y.log_on) graph.apply_log_x();
						if(name_quant == name_x_bef && si.param_x.log_on) graph.apply_log_y();
						if(name_quant == name_y_bef && si.param_y.log_on) graph.apply_log_y();
						
						graph_list.push_back(graph);
					}
				}
			}
		}
		break;
		
	case TORNADO_PLOT: emsg("Should not be tornado"); break;
	}
	
	auto content = create_sim_study_file(graph_list,out_dir,si);
	op.init(input);
	op.create_sim_study(out_dir+"output.bici",content);
	
	cout << endl << "RESULTS: In directory '" << out_dir << "'." << endl;
	cout << endl << "BICI-SCRIPT: File '" << out_dir << "output.bici'." << endl;
}


/// Checks parameter exists and makes sure values within prior
void SimStudy::check_param(SimStudyParam param, const Model &model) const 
{
	if(!param.data_param){                    // Checks parameter exists and makes sure values within prior
		auto pr = get_param_ref(param.name,model);
		if(pr.th == UNSET || pr.index == UNSET){
			run_error("Parameter '"+param.name+"' could not be found in the model.");
		}
			
		auto pb = model.param_bounds(pr);
			
		if(pb.min != UNSET && pb.max != UNSET){
			for(auto va : param.value_sim){
				if(va <= pb.min || va >= pb.max){
					run_error("Parameter values for '"+param.name+"' are outside of the range ("+tstr(pb.min)+" - "+tstr(pb.max)+") specified by the prior.");
				}
			}
		}
	}
}
		
		
/// Alters parameter value model
void SimStudy::alter_param(const SimStudyParam &param, SimStudyRun &ssr, double value, Output &output) const
{
	if(param.data_param){ // If parameter in data specification then alters that
		auto sub = false;
		auto rep = tstr(ssr.value);
		auto na = "$"+param.name;
		auto len = na.length();
		for(auto &st : ssr.data_sim_lines){			
			auto i = 0u;
			while(i+len < st.length()){
				if(st.substr(i,len) == na){
					sub = true;
					st = st.substr(0,i)+rep+st.substr(i+len);
				}
				i++;
			}
		}
		
		if(!sub) run_error("Could not find parameter '"+na+"' in the data specification.");
	}				
	else{              // If parameter in BICI-script then alter that
		output.change_sim_value(param.name,value);
	}
}

	
/// Sets up a 2d parameter scan
void SimStudy::scan2d_setup(string spec_file, ExtFactor ext_factor, string file, int argc, char** argv) 
{
	auto nc = num_core();
	if(nc != 1) run_error("Setup requires only one core");
	
	if(!end_str(file,".bici")) run_error("The file does not end in '.bici'");
	
	auto si = load_spec_info(SCAN2D_PLOT,spec_file,file,argc,argv);
	
	auto out_dir = si.output_dir+"/";
	auto run_dir = out_dir+"run/";
	auto op_dir = out_dir+"op/";

	auto ncore_inf = 1u;
	
	vector <SimStudyRun> sim_study_run;
	{                                        // Removes data and copies into 
		Model model(INF,ext_factor,true); 
		Mpi mpi(UNSET,model);   
		Output output(model,mpi);    
		Input input(model,file,UNSET,mpi,true);// Imports information from input into model
		
		if(input.datadir != "") alert_input("Scanning can currently only be run on BICI-script with embedded files (i.e. no separate data directory).");
		
		output.init(input);

		check_param(si.param_x,model);
		
		sim_study_run = get_sim_study_run(si,run_dir,si.data_sim);

		const auto &det = model.details;
	
		ncore_inf = det.nchain/det.num_per_core;
	
		delete_files(model,output,out_dir,run_dir,op_dir,spec_file);
	
		for(auto r = 0u; r < sim_study_run.size(); r++){
			auto &ssr = sim_study_run[r];
			
			alter_param(si.param_x,ssr,ssr.value_x,output);
			alter_param(si.param_y,ssr,ssr.value_y,output);
			
			output.copy(sim_study_run[r].file);
		}
	}
	
	run_sim_data(si,op_dir,sim_study_run,ncore_inf,ext_factor,file,"scan2d-res",spec_file);
}


/// Determines if a quantity is a statistic
bool SimStudy::is_tt_stat(string na) const 
{
	if(na == "N^origin" || na == "N^infected" || na == "N^unobs" || 
	   na == "N^mut-tree" || na == "N^mut-origin" || na == "t^root" || na == "α^IPA") return true;
	
	return false;
}


/// Gets tha value of a parameter
double SimStudy::get_param_value(string na, const Model &model) const 
{
	if(is_tt_stat(na)) return UNSET;
	
	auto pr = get_param_ref(na,model);
	
	const auto &par = model.param[pr.th];
	const auto &ef = par.element_ref[pr.index];
	if(ef.cons != true) run_error("Could not find value for parameter '"+na+"'");
	
	return model.constant.value[ef.index];
}

			
/// Gets a parameter reference from a parameter name
ParamRef SimStudy::get_param_ref(string na, const Model &model) const
{;
	auto prop = get_param_prop(na);
	const auto &param = model.param;
	
	auto pna = add_escape_char(prop.name);
	
	ParamRef pr;
	
	auto th = 0u; while(th < param.size() && add_escape_char(param[th].name) != pna) th++;
	if(th == param.size()) run_error("Could not find parameter '"+na+"'");
	
	auto index = 0u;
	
	const auto &par = param[th];
	if(par.N == 1){
		if(prop.dep.size() != 0) emsg("Problem loading parameter '"+na+"'");
	}
	else{
		if(prop.dep.size() != par.dep.size()) run_error("Dependency wrong for parameter '"+na+"'");
		
		for(auto d = 0u; d < par.dep.size(); d++){
			const auto &de = par.dep[d];
			auto j = find_in(de.list,prop.dep[d]);
			if(j == UNSET) emsg("Problem with dependency");
			index += de.mult*j;
		}
	}
	
	pr.th = th; pr.index = index;
	
	return pr;
}


/// Loads up information about stopping extinction
ExtinctInfo SimStudy::load_extinction(string te) const
{
	string wa = "In the specification file, ";
	
	te =  trim_with_tab(remove_quote(te));
	
	auto spl = split(te,',');
	
	if(spl.size() > 2) alert_input(wa+"the 'stop-extinction' definition '"+te+"' is not recognised");
	
	auto tra = spl[0];

	auto spl2 = split(tra,'>');
	if(spl2.size() != 2) alert_input(wa+"the 'stop-extinction' transition '"+tra+"' is not recognised");
	if(!end_str(spl2[0],"-")) alert_input(wa+"the 'stop-extinction' transition '"+tra+"' is not recognised");	
	
	ExtinctInfo ei;
	ei.on = true;
	ei.trans = tra;
	ei.comp_i = trim_with_tab(spl2[0].substr(0,spl2[0].size()-1));
	ei.comp_f = trim_with_tab(spl2[1]);

	if(spl.size() == 2){
		auto num_str = spl[1];
		auto num = number(num_str);
		if(num == UNSET) alert_input(wa+"the 'stop-extinction' transition number '"+num_str+"' is not recognised");
		if(num <= 0) alert_input(wa+"the 'stop-extinction' transition number '"+num_str+"' must be positive");
		if(num != (int) num) alert_input(wa+"the 'stop-extinction' transition number '"+num_str+"' must be an integer");
		
		ei.min_trans = num;
	}
	else{
		ei.min_trans = 4;
	}

	return ei;
}
