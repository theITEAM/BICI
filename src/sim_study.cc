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


/// Loads up a specification file
SpecInfo SimStudy::load_spec_info(SpecInfoType type, string spec_file)
{
	ifstream fin(spec_file);
	if(!fin) alert_input("File '"+spec_file+"' could not be loaded");
	
	vector <string> lines;
	
	string line;
	do{
		getline(fin,line);
		remove_cr(line);
		line = trim(line);
		if(line != "") lines.push_back(line);
		if(fin.eof()) break;
	}while(true);
		
	SpecInfo si;
	si.type = type;
	si.n = 20;
	si.log_on = false;
	si.data_param = false;
	si.para = true;
				
	double min = UNSET, max = UNSET;
	string wa = "In the spcification ";
		
	for(auto li : lines){
		if(begin_str(li,"{") && end_str(li,"}")){
			auto info = li.substr(1,li.length()-2);
			
			wa = "In specification '"+info+"' ";
			
			auto spl = split(info,' ');
			
			
			for(auto i = 1u; i < spl.size(); i++){
				auto va = trim(spl[i]);
				if(va != ""){
					auto spl2 = split(va,'=');
					
					if(spl2.size() != 2){
						if(spl2.size() == 1) run_error(wa+"syntax error in '"+va+"'. This should contain an '=' sign.");
						else run_error(wa+"syntax error in '"+va+"'. This should not contain multiple '=' signs.");
					}
					
					auto ta = spl2[0];
					auto value = trim(remove_quote(spl2[1]));

					auto done = false;
					
					if(ta == "param"){
						done = true;
						if(type != SCAN_PLOT) run_error(wa+"the 'param' option should only be specified for scan plots");
						
						if(begin_str(value,"$")){
							value = value.substr(1);
							si.data_param = true;
						}
						si.param_name = value;
					}
					
					if(ta == "range"){
						done = true;
						if(type != SCAN_PLOT) run_error(wa+"the 'range' option should only be specified for scan plots");
						
						auto spl3 = split(value,',');
						
						auto fl = false;
						if(spl3.size() != 2) fl = true;
						else{
							min = number(spl3[0]);
							max = number(spl3[1]);
							if(min == UNSET || max == UNSET) fl = true;
						}
						
						if(fl){
							run_error(wa+"the value for range '"+value+"' is not valid.");
						}
					}
					
					if(ta == "log"){
						done = true;
						if(value == "true") si.log_on = true;
						else{
							if(value == "false") si.log_on = false;
							else{
								run_error(wa+"the value for log '"+value+"' is not valid.");
							}
						}
					}
				
					if(ta == "n"){
						done = true;
						si.n = number(value);
						if(si.n == UNSET) run_error(wa+"the value for n '"+value+"' is not valid.");
						if(si.n <= 0) run_error(wa+"the value for n '"+value+"' must be positive.");
						if((unsigned int) si.n != si.n) run_error(wa+"the value for n '"+value+"' must be an integer.");
					}
					
					if(ta == "para"){
						done = true;
						if(value == "true") si.para = true;
						else{
							if(value == "false") si.para = false;
							else{
								run_error(wa+"the value for para '"+value+"' is not valid.");
							}
						}
					}	
							
					if(ta == "stop-extinction"){
						done = true;
						si.extinct_info = load_extinction(value);
					}
					
					if(ta == "suffix"){
						done = true;
						si.suffix = value;
						
						check_suffix(value);
					}
					
					if(!done){
						run_error(wa+"the value '"+spl2[0]+"' is not understood.");
					}
				}
			}
		}
		else{
			si.data_sim.push_back(li);
		}
	}

	if(type == SCAN_PLOT){
		if(si.param_name == "") run_error(wa+"a value for 'param' must be set.");
		
		if(min == UNSET || max == UNSET){
			run_error(wa+"a value for 'range' must be set.");
		}
	
		if(min >= max) run_error(wa+"the minimum must be smaller than the maximum.");
	
		if(si.log_on){
			if(min <= 0) run_error(wa+"the minimum must be positive when log is used.");
		}

		for(auto i = 0u; i <= si.n; i++){
			if(si.log_on){
				si.value_sim.push_back(exp(log(min)+(log(max)-log(min))*double(i)/si.n));	
			}
			else{
				si.value_sim.push_back(min+(max-min)*double(i)/si.n);
			}
		}
	}
	
	return si;
}


/// Deletes any exisiting files or observation parameters
void SimStudy::delete_files(const Model &model, Output &output, string tor_dir, string run_dir, string op_dir, string spec_file)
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
	
	
	output.ensure_directory(tor_dir);
	output.ensure_directory(run_dir);
	output.ensure_directory(op_dir);
	
	// Copies spec_file into output directory
	ifstream fin(spec_file);
	if(!fin) alert_input("File '"+spec_file+"' could not be loaded");
	
	ofstream fout(tor_dir+"/spec_file.txt");

	string line;
	do{
		getline(fin,line);
		remove_cr(line);
		line = trim(line);
		fout << line << endl;
		if(fin.eof()) break;
	}while(true);
}

		
/// Sets up a tornado run
void SimStudy::tornado_setup(string spec_file, ExtFactor ext_factor, string file) 
{
	auto nc = num_core();
	if(nc != 1) run_error("Setup requires only one core");
	
	if(!end_str(file,".bici")) run_error("The file does not end in '.bici'");
	
	auto name = file.substr(0,file.length()-5);
	
	auto si = load_spec_info(TORNADO_PLOT,spec_file);
	
	auto na = name+"_tornado";
	if(si.suffix != "") na += "_"+si.suffix;

	auto tor_dir = na+"/";
	auto run_dir = tor_dir+"run/";
	auto op_dir = tor_dir+"op/";
	
	auto ncore_inf = 1u;
	
	auto sim_study_run = get_sim_study_run(si.n,run_dir,si.data_sim);

	{                                        // Removes data and copies into 
		Model model(INF,ext_factor,true); 
		Mpi mpi(UNSET,model);   
		Output output(model,mpi);  
		Input input(model,file,UNSET,mpi,true);   // Imports information from input into model

		if(input.datadir != "") alert_input("Tornado can currently only be run on BICI-script with embedded files (i.e. no separate data directory).");
	
		output.init(input);

		const auto &det = model.details;
		
		ncore_inf = det.nchain/det.num_per_core;
			
		delete_files(model,output,tor_dir,run_dir,op_dir,spec_file);
		
		for(auto r = 0u; r < sim_study_run.size(); r++){
			output.copy(sim_study_run[r].file);
		}
	}

	run_sim_data(name,op_dir,si.para,sim_study_run,ncore_inf,ext_factor,file,"tornado-res",spec_file,si.extinct_info,si.suffix);
}


/// Gets a list of files for replicates
vector <SimStudyRun> SimStudy::get_sim_study_run(unsigned int n, string run_dir, const vector <string> &data_sim_lines) const
{
	vector <SimStudyRun> sim_study_run;
	for(auto r = 0u; r < n; r++){
		SimStudyRun vr; 
		vr.file = run_dir+"Run_"+tstr(r+1)+".bici";
		vr.data_sim_lines = data_sim_lines;
		sim_study_run.push_back(vr);
	}
	
	return sim_study_run;
}

	
/// Runs simulations and generates data
void SimStudy::run_sim_data(string name, string op_dir, bool para_run, const vector <SimStudyRun> &sim_study_run, unsigned int ncore_inf, ExtFactor ext_factor, string file, string com, string spec_file, const ExtinctInfo &extinct_info, string suffix) const
{
	percentage_start(RUN_PER);
	for(auto r = 0u; r < sim_study_run.size(); r++){  
		percentage(r,sim_study_run.size());
		
		const auto &vr = sim_study_run[r]; 
		
		auto fi = vr.file;
	
		{   // Simulates state
			Model model(SIM,ext_factor,true); 
			Mpi mpi(UNSET,model);   
			Output output(model,mpi,true);    
			Input input(model,fi,r,mpi,true);  
			output.init(input);
	
			Simulate simu(model,output,mpi,true);
			auto loop = 0u, loop_max = 100u;
			do{
				simu.run();
				if(!simu.extinction_criterion(extinct_info)) break;
				output.clear();
				loop++;
			}while(loop < loop_max);
			if(loop == loop_max) run_error("Could not satisfy 'stop-extinction' criterion within "+tstr(loop_max)+" simulations from the model.");
				
			output.end(fi,UNSET);
		}
		
		{ // Generates data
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
	
	auto spl = split(name,'/');
	
	auto scr = spl[spl.size()-1];
	if(suffix != "") scr += "_"+suffix;
	scr += "_script";             // Output the script for running inference
	scr += ".sh";
	
	string code = "./bici-para";
#ifdef WINDOWS
	code = "./bici-core.exe";
#endif
	
	ofstream fout(scr);		
	check_open(fout,scr);
	
	for(auto r = 0u; r < sim_study_run.size(); r++){
		auto fi = sim_study_run[r].file; 
		
		fout << "echo ''" << endl;
		fout << "echo ''" << endl;
		fout << "echo 'Run " << fi << "'" << endl;
		if(para_run) fout << "nohup ";
		if(ncore_inf > 1) fout << "mpirun -n " << ncore_inf << " "; 

		fout << code << " \"" << fi << "\" -seed=" << r << " inf";
		if(para_run) fout << " > " << op_dir << "inf_" << r << ".txt 2>&1&";
		fout << endl << endl;
	}
	
	fout << "echo ''" << endl;

	if(para_run){
		fout << "echo \"WHEN INFERENCE COMPLETE: " << code << " '" << file << "' " << com << " '" << spec_file << "'" << endl;
	}		
	else{
		fout << code << " '" << file << "' " << com << " '" << spec_file << "'" << endl;
	}
	
	cout << endl;

#ifdef WINDOWS
#else
	cout << "MAKE EXECUTABLE: chmod +x " << scr << endl;
#endif

	cout << "RUN SCRIPT: ./" << scr << endl; 
}

	
/// Used to order proposal speeds
bool Stat_ord (const Stat &st1, const Stat &st2)                      
{ return (st1.mean < st2.mean); };  


/// Makes sure each table has the same row (otherwise missing data could cause different sizes) 
vector <Table> SimStudy::consistent_row(const vector <Table> &list) const
{
	vector <string> row_sel;
	
	for(const auto &ta : list){
		if(ta.nrow > row_sel.size()){
			row_sel.clear();
			for(const auto &row : ta.ele) row_sel.push_back(row[0]);
		}
	}
	
	auto N = row_sel.size();
	
	vector <Table> list_new;
	
	for(const auto &ta : list){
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
		
		list_new.push_back(ta_new);
	}
	
	return list_new;
}


/// Accounts for unset value
string SimStudy::us(double val) const
{
	if(val == UNSET) return "NA";
	return tstr(val);
}	
	
/// Adds a line to a graph
void Graph::add_point(string file, unsigned int xcol, unsigned int ycol, unsigned int lw, PointType point_type, string col, string key)
{
	GraphElement ge;
	ge.type = POINT_GT;
	ge.file = file;
	ge.xcol = xcol;
	ge.ycol = ycol;
	ge.lw = lw;
	ge.line_type = SOLID_LINE;
	ge.point_type = point_type;
	ge.col = col;
	ge.key = key;
	
	auto tab = load_table_simp(file);
	for(auto r = 0u; r < tab.nrow; r++){
		GraphPos gp;
		gp.x = number(tab.ele[r][xcol-1]);
		gp.y = number(tab.ele[r][ycol-1]);
		gp.min = UNSET;
		gp.max = UNSET;
		ge.pos.push_back(gp);
	}
	
	ele.push_back(ge);
}

/// Adds a line to a graph
void Graph::add_line(string file, unsigned int xcol, unsigned int ycol, unsigned int lw, LineType line_type,string col, string key)
{
	GraphElement ge;
	ge.type = LINE_GT;
	ge.file = file;
	ge.xcol = xcol;
	ge.ycol = ycol;
	ge.lw = lw;
	ge.line_type = line_type;
	ge.point_type = CROSS_PT; 
	ge.col = col;
	ge.key = key;
	
	auto tab = load_table_simp(file);
	for(auto r = 0u; r < tab.nrow; r++){
		GraphPos gp;
		gp.x = number(tab.ele[r][xcol-1]);
		gp.y = number(tab.ele[r][ycol-1]);
		gp.min = UNSET;
		gp.max = UNSET;
		ge.pos.push_back(gp);
	}
	
	ele.push_back(ge);
}


/// Adds x errorbar to a graph
void Graph::add_xerror(string file, unsigned int xcol, unsigned int ycol, unsigned int mincol, unsigned int maxcol, unsigned int lw, LineType line_type, string col, string key)
{
	GraphElement ge;
	ge.type = XERROR_GT;
	ge.file = file;
	ge.xcol = xcol;
	ge.ycol = ycol;
	ge.mincol = mincol;
	ge.maxcol = maxcol;
	ge.lw = lw;
	ge.line_type = line_type;
	ge.point_type = CROSS_PT;
	ge.col = col;
	ge.key = key;
	
	auto tab = load_table_simp(file);
	for(auto r = 0u; r < tab.nrow; r++){
		GraphPos gp;
		gp.x = number(tab.ele[r][xcol-1]);
		gp.y = number(tab.ele[r][ycol-1]);
		gp.min = number(tab.ele[r][mincol-1]);
		gp.max = number(tab.ele[r][maxcol-1]);
		ge.pos.push_back(gp);
	}

	ele.push_back(ge);
}


/// Adds y errorbar to a graph
void Graph::add_yerror(string file, unsigned int xcol, unsigned int ycol, unsigned int mincol, unsigned int maxcol, unsigned int lw, LineType line_type, string col, string key)
{
	GraphElement ge;
	ge.type = YERROR_GT;
	ge.file = file;
	ge.xcol = xcol;
	ge.ycol = ycol;
	ge.mincol = mincol;
	ge.maxcol = maxcol;
	ge.lw = lw;
	ge.line_type = line_type;
	ge.point_type = CROSS_PT;
	ge.col = col;
	ge.key = key;
	
	auto tab = load_table_simp(file);
	for(auto r = 0u; r < tab.nrow; r++){
		GraphPos gp;
		gp.x = number(tab.ele[r][xcol-1]);
		gp.y = number(tab.ele[r][ycol-1]);
		gp.min = number(tab.ele[r][mincol-1]);
		gp.max = number(tab.ele[r][maxcol-1]);
		ge.pos.push_back(gp);
	}

	ele.push_back(ge);
}


/// Converts from number to a string
string SimStudy::num_str(double val) const 
{
	if(val == UNSET) return "";
	return tstr(val);
}

/// Creates file which can be loaded by BICI interface				
string SimStudy::create_sim_study_file(const vector <Graph> &graph) const
{
	stringstream ss;
	for(const auto &gr : graph){
		ss << gr.x_label << "|" << gr.y_label << "|";
		ss << num_str(gr.xmin) << "|" << num_str(gr.xmax) << "|";
		ss << num_str(gr.ymin) << "|" << num_str(gr.ymax) << "|";
		
		ss << gr.ele.size() << "|";
		for(const auto &el : gr.ele){
			switch(el.type){
			case LINE_GT: ss << "line"; break;
			case POINT_GT: ss << "point"; break;
			case XERROR_GT: ss << "x-error"; break;
			case YERROR_GT: ss << "y-error"; break;
			}
			ss << "|";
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
		ss << endl;
	}
	
	return ss.str();
}


/// Creates a graph
Graph SimStudy::create_graph(string x_label, string y_label, double xmin, double xmax, double ymin, double ymax) const
{
	Graph graph;
	graph.x_label = x_label;
	graph.y_label = y_label;
	graph.xmin = xmin;
	graph.xmax = xmax;
	graph.ymin = ymin;
	graph.ymax = ymax;
	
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
						if(begin_str(spl[1],"$") && si.param_name == spl[1].substr(1) && si.data_param){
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
void SimStudy::tornado_result(string spec_file, ExtFactor ext_factor, bool no_question, string file)
{
	auto si = load_spec_info(TORNADO_PLOT,spec_file);
	
	Model model_base(SIM,ext_factor,no_question);  
	Mpi mpi_base(UNSET,model_base);
	Output op(model_base,mpi_base);      
	Input input(model_base,file,UNSET,mpi_base,true);
	
	if(!end_str(file,".bici")) run_error("The file does not end in '.bici'");
	auto name = file.substr(0,file.length()-5);
	
	auto na = name+"_tornado";
	if(si.suffix != "") na += "_"+si.suffix;
	
	auto tor_dir = na+"/";
	auto run_dir = tor_dir+"run/";
	auto op_dir = tor_dir+"op/";
	
	if(!op.directory_exist(tor_dir)){
		run_error("The directory '"+tor_dir+"' does not exist. Has analysis been performed?");
	}
	
	if(!op.directory_exist(run_dir)){
		run_error("The directory '"+run_dir+"' does not exist. Has analysis been performed?");
	}
	
	auto nrun = si.n;
	
	auto sim_study_run = get_sim_study_run(nrun,run_dir,vector<string>());
		
	vector <Table> param_stats;
	vector <Table> pred_acc_stats;
		
	percentage_start(RUN_PER);
	for(auto r = 0u; r < sim_study_run.size(); r++){
		percentage(r,sim_study_run.size());
	
		auto fi = sim_study_run[r].file;
		
		Model model(INF,ext_factor,no_question);  
		Mpi mpi(UNSET,model);
		Output output(model,mpi,true);           
		Input input(model,fi,UNSET,mpi,true);    
		
		{
			const auto &tab = model.inf_param_stats;
			if(tab.heading.size() == 0) run_error("Parameter statistics could not be found. Have you run the script?");
		
			param_stats.push_back(tab);
		}
		
		{
			const auto &tab = model.inf_pred_acc;
			if(tab.heading.size() > 0){
				pred_acc_stats.push_back(tab);
			}
		}
	}
	
	param_stats = consistent_row(param_stats);
	
	percentage_end();
	
	vector <Graph> graph_list;
	
	{
		auto R = param_stats.size(); 
		
		const auto &tab0 = param_stats[0];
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
			auto file = tor_dir+"ESS.csv";
			ofstream fout(file);
			check_open(fout,file);
			
			fout << "Run";

			for(auto i = 0u; i < N; i++) fout << ",\"" << add_escape_char(tab0.ele[i][0]) << " ESS\"";
			fout << endl;
			
			for(auto r = 0u; r < R; r++){
				const auto &tab = param_stats[r];
				fout << (r+1);
				for(auto i = 0u; i < N; i++){
					Stat st; 
					st.mean = number(tab.ele[i][1]);
					st.sd = number(tab.ele[i][2]);
					st.CImin = number(tab.ele[i][3]);
					st.CImax = number(tab.ele[i][4]);
					stat[i].push_back(st);
					
					fout << "," << tab.ele[i][5];
				}				
				fout << endl;
			}
		}
		
		{	
			auto file = tor_dir+"GR.csv";
			ofstream fout(file);
			check_open(fout,file);
			
			fout << "Run";
			for(auto i = 0u; i < N; i++) fout << ",\"" << add_escape_char(tab0.ele[i][0]) << " GR\"";
			fout << endl;
			
			for(auto r = 0u; r < R; r++){
				const auto &tab = param_stats[r];
				
				fout << (r+1);
				for(auto i = 0u; i < N; i++) fout << "," << tab.ele[i][6];
				fout << endl;
			}
		}
		
		string tname = "result.csv";
		{	
			auto file = tor_dir+tname;
			ofstream fout(file);
			check_open(fout,file);
			
			fout << "Sorted Run";
			for(auto i = 0u; i < N; i++){
				auto na = add_escape_char(tab0.ele[i][0]);
				fout << ",\"" << na << " value\"" << ",\"" << na << " (post. mean)\"" << ",\"" << na << " (CI min)\"" << ",\"" << na << " (CI max)\"";
			}
			fout << endl;
			
			for(auto i = 0u; i < N; i++){
				sort(stat[i].begin(),stat[i].end(),Stat_ord);
			}
				
			for(auto r = 0u; r < R; r++){
				fout << (r+1);
				for(auto i = 0u; i < N; i++){
					fout << ",";
					if(value[i] == UNSET) value_unset[i] = true;
					fout << us(value[i]) << "," << us(stat[i][r].mean) << "," << us(stat[i][r].CImin) << "," << us(stat[i][r].CImax);
				}
				fout << endl;
			}
		}
		
		auto un_name = "uncertainty.csv";
		{	
			auto file = tor_dir+un_name;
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
				
				auto sd_av = 0.0, mean_av = 0.0;
				for(auto r = 0u; r < R; r++){
					mean_av += stat[i][r].mean;
					sd_av += stat[i][r].sd;
				}
				mean_av /= R;
				sd_av /= R;
			
				fout << sd_av/mean_av;
			}		
			fout << endl;
		}
		
		auto gp = tor_dir+"gp/";
		op.ensure_directory(gp);

		{ // Creates lines for true value
			auto file = gp+"true_value.csv";
			ofstream fout(file);
			check_open(fout,file);
			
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
		
		{  // Creates gp scripts
			auto file = gp+"gp_single.txt";
			ofstream fout(file);
			check_open(fout,file);
			fout << gp_header();
	
			auto file2 = gp+"gp.txt";
			ofstream fout2(file);
			check_open(fout2,file);
			fout2 << gp_header_multi();

			for(auto i = 0u; i < N; i++){
				auto name = tab0.ele[i][0];
				
				auto graph = create_graph(name,"",UNSET,UNSET,0,nrun+1);
				graph.add_point(tor_dir+"/"+tname,3+4*i,1,4,CROSS_PT,"#000000","");
				graph.add_xerror(tor_dir+"/"+tname,3+4*i,1,3+4*i+1,3+4*i+2,4,SOLID_LINE,"#000000","");
				graph.add_line(tor_dir+"/gp/"+"true_value.csv",2+i,1,4,DASH_LINE,"#0000ff","");
	
				add_gnuplot(graph,fout);
				
				add_gnuplot(graph,fout2);
				
				graph_list.push_back(graph);
			}
		}
	
		/*
		{  // Creates gp scripts
			auto file = gp+"gp.txt";
			ofstream fout(file);
			check_open(fout,file);
		
			fout << gp_header_multi();
			
			auto graph = create_graph(name,"",UNSET,UNSET,0,nrun+1);
			graph.add_point(tor_dir+"/"+tname,3+4*i,1,4,CROSS_PT,"#000000","");
			graph.add_xerror(tor_dir+"/"+tname,3+4*i,1,3+4*i+1,3+4*i+2,4,SOLID_LINE,"#000000","");
			graph.add_line(tor_dir+"/gp/"+"true_value.csv",2+i,1,4,DASH_LINE,"#0000ff","");
	
	
			fout << "set yrange [0:" << nrun+1 << "]" << endl;
			fout << "unset ytics" << endl;

			for(auto i = 0u; i < N; i++){
				auto name = add_escape_char(tab0.ele[i][0]);
				
				name = convert_label(name);
				
				fout << "set xlabel '"+name+"' font ',15'" << endl;
				fout << "unset ylabel" << endl;

				fout << "plot '../" << tname << "' using " << 3+4*i << ":1 ps 1 lw 2 lc '#000000' notitle,\\" << endl;
				fout << "'../" << tname << "' using " << 3+4*i << ":1:" << 3+4*i+1 << ":" << 3+4*i+2 << " with xerrorbars ls 1 lw 2 notitle,\\" << endl;
				fout << "'true_value.csv' using " << 2+i << ":1 with lines ls 2 lw 2 notitle" << endl;
			}
		}
		*/
	}
	
	{
		auto R = pred_acc_stats.size(); 
		
		auto tab0 = pred_acc_stats[0];
		for(auto r = 0u; r < tab0.nrow; r++){
			vector <double> vec;
			for(auto j = 0u; j < R; j++){
				auto val = number(pred_acc_stats[j].ele[r][1]);
				if(val == UNSET) emsg("Prediction accuracy not a number");
				vec.push_back(val);
			}
			
			auto stat = get_statistic(vec);
			
			stringstream ss;
			ss << stat.mean << " (" << stat.CImin << " - " << stat.CImax << ")";
			tab0.ele[r][1] = ss.str();
		}
		
		auto tname = "pred_acc.csv";
		
		auto file = tor_dir+tname;
		ofstream fout(file);
		check_open(fout,file);
		
		fout << output_table(tab0);
	}

	auto content = create_sim_study_file(graph_list);
	op.init(input);
	op.create_sim_study(tor_dir+"output.bici",content);
	
	cout << endl << "RESULTS: In directory '" << tor_dir << "'." << endl;
	cout << endl << "BICI-SCRIPT: File '" << tor_dir << "output.bici'." << endl;
	//cout << "PLOT: Gnuplot can be used to plot results. Go to the 'gp' sub-directory and type 'gnuplot gp.txt' to generate graphs and 'ps2pdf gp.ps gp.pdf' to convert to pdf." << endl;
	
	cout << endl << "PLOT: Gnuplot can be used to plot results. Go to the 'gp' sub-directory and type 'gnuplot gp_single.txt' to generate graphs and 'ps2pdf gp_single.ps gp.pdf' to convert to pdf." << endl;
}


/// Adds a graph to a gnuplot file
void SimStudy::add_gnuplot(const Graph &gr, ofstream &fout) const
{
	if(gr.x_label != ""){		
		auto name = convert_label(add_escape_char(gr.x_label));	
		fout << "set xlabel '"+name+"' font ',30'" << endl;
	}
	else{
		fout << "unset xlabel" << endl;
	}
	
	//if(!is_tt_stat(na) && is_log(si,stat[i])) fout << "set logscale y" << endl; 
	//else fout << "unset logscale y" << endl; 
		
		
	if(gr.y_label != ""){		
		auto name = convert_label(add_escape_char(gr.y_label));	
		fout << "set ylabel '"+name+"' font ',30'" << endl;
	}
	else{
		fout << "unset ylabel" << endl;
	}
	
	fout << "plot ";
	
	for(const auto &el : gr.ele){
		fout << "'" <<  el.file << "' using ";
		switch(el.type){
		case POINT_GT: 
			fout << el.xcol << ":" << el.ycol << " ps 1 lw " << el.lw << " lc '" << el.col << "' ";
			break;
			
		case LINE_GT: 
			fout << el.xcol << ":" << el.ycol << " with lines lw " << el.lw << " lc '" << el.col << "' ";
			break;
		
		case XERROR_GT:
			fout << el.xcol << ":" << el.ycol << ":" << el.mincol << ":" << el.maxcol << " with xerrorbars lw " << el.lw << " lc '" << el.col << "' ";
			break;
			
		case YERROR_GT:
			fout << el.xcol << ":" << el.ycol << ":" << el.mincol << ":" << el.maxcol << " with errorbars lw " << el.lw << " lc '" << el.col << "' ";
			break;
		}
	}
}


/// CHecks that characters are allowed in the suffix
void SimStudy::check_suffix(string st) const
{
		string not_allow = "/<>:\"\\|?*";
	
	for(auto i = 0u; i < st.length(); i++){
		auto ch = st.substr(i,1);
		if(find_in(not_allow,ch) != UNSET){
			run_error("In the suffix '"+st+"' the character '"+ch+"' is not allowed");
		}
	}
}


/// Gets directory name
string SimStudy::get_scan_na(const SpecInfo &si) const
{
	auto na = add_escape_char(si.param_name);
	if(si.suffix != "") na += "_"+si.suffix;
	
	na = replace(na,"\\","");
	return na;
}


/// Sets up a parameter scan
void SimStudy::scan_setup(string spec_file, ExtFactor ext_factor, string file) 
{
	auto nc = num_core();
	if(nc != 1) run_error("Setup requires only one core");
	
	if(!end_str(file,".bici")) run_error("The file does not end in '.bici'");
	
	auto name = file.substr(0,file.length()-5);
	
	auto si = load_spec_info(SCAN_PLOT,spec_file);
	auto na = get_scan_na(si);
	
	auto tor_dir = name+"_scan_"+na+"/";
	auto run_dir = tor_dir+"run/";
	auto op_dir = tor_dir+"op/";

	auto ncore_inf = 1u;
	
	vector <SimStudyRun> sim_study_run;
	{                                        // Removes data and copies into 
		Model model(INF,ext_factor,true); 
		Mpi mpi(UNSET,model);   
		Output output(model,mpi);    
		Input input(model,file,UNSET,mpi,true);// Imports information from input into model
		
		if(input.datadir != "") alert_input("Scanning can currently only be run on BICI-script with embedded files (i.e. no separate data directory).");
		
		output.init(input);

		if(!si.data_param){                    // Checks parameter exists and makes sure values within prior
			auto pr = get_param_ref(si.param_name,model);
			if(pr.th == UNSET || pr.index == UNSET){
				run_error("Parameter '"+si.param_name+"' could not be found in the model.");
			}
			
			auto pb = model.param_bounds(pr);
			
			if(pb.min != UNSET && pb.max != UNSET){
				for(auto va : si.value_sim){
					if(va <= pb.min || va >= pb.max){
						run_error("Parameter values for '"+si.param_name+"' are outside of the range ("+tstr(pb.min)+" - "+tstr(pb.max)+") specified by the prior.");
					}
				}
			}
		}
		
		sim_study_run = get_sim_study_run(si.value_sim.size(),run_dir,si.data_sim);
		
		const auto &det = model.details;
	
		ncore_inf = det.nchain/det.num_per_core;
	
		delete_files(model,output,tor_dir,run_dir,op_dir,spec_file);
	
		for(auto r = 0u; r < sim_study_run.size(); r++){
			if(si.data_param){ // If parameter in data specification then alters that
				auto sub = false;
				auto rep = tstr(si.value_sim[r]);
				auto na = "$"+si.param_name;
				auto len = na.length();
				for(auto &st : sim_study_run[r].data_sim_lines){			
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
				output.change_sim_value(si.param_name,si.value_sim[r]);
			}
			output.copy(sim_study_run[r].file);
		}
	}
	
	run_sim_data(name+"_"+na,op_dir,si.para,sim_study_run,ncore_inf,ext_factor,file,"scan-res",spec_file,si.extinct_info,si.suffix);
}


/// Makes sure not all values are zero (otherwise gnuplot interprets as undefined)
bool SimStudy::is_log(const SpecInfo &si, vector <Stat> &stat) const
{
	if(si.log_on == false) return false;
	
	auto fl = false;
	for(auto r = 0u; r < stat.size(); r++){
		if(stat[r].mean <= 0) fl = true;
		if(stat[r].CImin <= 0) fl = true;
		if(stat[r].CImax <= 0) fl = true;
	}
	
	if(fl == true) return false;
	return true;
}


/// Combines results from scan runs
void SimStudy::scan_result(string spec_file, ExtFactor ext_factor, bool no_question, string file)
{
	auto si = load_spec_info(SCAN_PLOT,spec_file);
	
	Model model_base(SIM,ext_factor,no_question);  
	Mpi mpi_base(UNSET,model_base);
	Output op(model_base,mpi_base);      
	Input input(model_base,file,UNSET,mpi_base,true);

	if(!end_str(file,".bici")) run_error("The file does not end in '.bici'");
	auto name = file.substr(0,file.length()-5);
	
	auto na = get_scan_na(si);
	
	auto pname = si.param_name;
	
	auto tor_dir = name+"_scan_"+na+"/";
	auto run_dir = tor_dir+"run/";
	
	if(!op.directory_exist(tor_dir)){
		run_error("The directory '"+tor_dir+"' does not exist. Has analysis been performed?");
	}
	
	if(!op.directory_exist(run_dir)){
		run_error("The directory '"+run_dir+"' does not exist. Has analysis been performed?");
	}

	auto prop = get_param_prop(si.param_name);
	
	auto sim_study_run = get_sim_study_run(si.value_sim.size(),run_dir,vector<string>());
		
	vector <Table> param_stats;
	
	percentage_start(RUN_PER);
	for(auto r = 0u; r < sim_study_run.size(); r++){
		percentage(r,sim_study_run.size());
	
		auto fi = sim_study_run[r].file;
		
		Model model(INF,ext_factor,no_question);  
		Mpi mpi(UNSET,model);
		Output output(model,mpi,true);           
		Input input(model,fi,UNSET,mpi,true);    
		
		const auto &tab = model.inf_param_stats;
		if(tab.heading.size() == 0) run_error("Parameter statistics could not be found. Have you run the script?");
		
		param_stats.push_back(tab);
	}
	
	param_stats = consistent_row(param_stats);
		
	percentage_end();
	
	auto R = param_stats.size(); 
	
	const auto &tab0 = param_stats[0];
	auto N = tab0.nrow;
	
	vector <string> param_vec;
	for(auto i = 0u; i < N; i++){
		param_vec.push_back(tab0.ele[i][0]);
	}
		
	auto value = get_parameter_values(param_vec,si,model_base);
	
	vector < vector <Stat> > stat;
	stat.resize(N);
	
	{	
		auto file = tor_dir+"ESS.csv";
		ofstream fout(file);
		check_open(fout,file);
		
		fout << "Run,\"" << si.param_name << " value\"";
		for(auto i = 0u; i < N; i++) fout << ",\"" << add_escape_char(tab0.ele[i][0]) << " ESS\"";
		fout << endl;
		
		for(auto r = 0u; r < R; r++){
			const auto &tab = param_stats[r];
			
			fout << (r+1) << "," << si.value_sim[r];
			for(auto i = 0u; i < N; i++){
				Stat st; 
				st.mean = number(tab.ele[i][1]);
				st.sd = number(tab.ele[i][2]);
				st.CImin = number(tab.ele[i][3]);
				st.CImax = number(tab.ele[i][4]);
				stat[i].push_back(st);
				
				fout << "," << tab.ele[i][5];
			}				
			fout << endl;
		}
	}
	
	{	
		auto file = tor_dir+"GR.csv";
		ofstream fout(file);
		check_open(fout,file);
		
		fout << "Run,\"" << pname << " value\"";
		for(auto i = 0u; i < N; i++) fout << ",\"" << add_escape_char(tab0.ele[i][0]) << " GR\"";
		fout << endl;
		
		for(auto r = 0u; r < R; r++){
			const auto &tab = param_stats[r];
			
			fout << (r+1) << "," << si.value_sim[r];
			for(auto i = 0u; i < N; i++) fout << "," << tab.ele[i][6];
			fout << endl;
		}
	}

	vector <bool> value_unset(N,false);		

	string tname = "result.csv";
	{	
		auto file = tor_dir+tname;
		ofstream fout(file);
		check_open(fout,file);
		
		fout << "Run," << si.param_name;
		for(auto i = 0u; i < N; i++){
			auto na = add_escape_char(tab0.ele[i][0]);
			auto prop2 = get_param_prop(na);
		
			fout << ",\"" << na << " value\"" << ",\"" << na << " (post. mean)\"" << ",\"" << na << " (CI min)\"" << ",\"" << na << " (CI max)\"";
		}
		fout << endl;

		for(auto r = 0u; r < R; r++){
			fout << (r+1);
			fout << "," << si.value_sim[r];
			for(auto i = 0u; i < N; i++){
				fout << ",";
				
				if(value[i] == UNSET)	value_unset[i] = true;
				fout << us(value[i]); 
			
				fout << "," << us(stat[i][r].mean) << "," << us(stat[i][r].CImin) << "," << us(stat[i][r].CImax);
			}
			fout << endl;
		}
	}
	
	auto gp = tor_dir+"gp/";
	op.ensure_directory(gp);
	
	vector <Graph> graph_list;
	
	{  // Creates gp scripts
		auto file = gp+"gp_single.txt";
		ofstream fout(file);
		check_open(fout,file);
		fout << gp_header();

		auto file2 = gp+"gp.txt";
		ofstream fout2(file);
		check_open(fout2,file);
		fout2 << gp_header_multi();

		if(si.log_on) fout << "set logscale x" << endl; 
				
		fout << "set size square" << endl;
		
		auto namex = si.param_name;
		input.remove_escape_char(namex);
		auto name_scan = namex;
		if(!si.data_param) namex = "True "+namex;
	
		for(auto i = 0u; i < N; i++){
			auto namey = tab0.ele[i][0];
			
			auto graph = create_graph(namex,namey,UNSET,UNSET,UNSET,UNSET);
			graph.add_point(tor_dir+"/"+tname,2,4+4*i,4,CROSS_PT,"#000000","");
			graph.add_yerror(tor_dir+"/"+tname,2,4+4*i,4+4*i+1,4+4*i+2,4,SOLID_LINE,"#000000","");
	
			if(name_scan == namey){
				graph.add_line(tor_dir+"/"+tname,2,2,4,DASH_LINE,"#0000ff","");
			}
			else{
				if(!value_unset[i]){	
					graph.add_line(tor_dir+"/"+tname,2,3+4*i,4,DASH_LINE,"#0000ff","");
				}
			}
			
			add_gnuplot(graph,fout);
				
			add_gnuplot(graph,fout2);
				
			graph_list.push_back(graph);
		}
	}

	/*
	{  // Creates gp scripts
		auto file = gp+"gp.txt";
		ofstream fout(file);
		check_open(fout,file);
	
		fout << gp_header_multi();
		if(si.log_on){
			fout << "set logscale x" << endl; 
			fout << "set logscale y" << endl; 
		}
		fout << "set size square" << endl;
		
		auto namex = get_si_name(si);
			
		for(auto i = 0u; i < N; i++){
			auto namey = add_escape_char(tab0.ele[i][0]);
			namey = convert_label(namey);
			
			fout << "set xlabel '"+namex+"' font ',15'" << endl;
			fout << "set ylabel '"+namey+"' font ',15'" << endl;
			
			fout << "plot '../" << tname << "' using " << 2 << ":" << 4+4*i << " ps 1 lw 2 lc '#000000' notitle,\\" << endl;
			fout << "'../" << tname << "' using " << 2 << ":" << 4+4*i << ":" << 4+4*i+1 << ":" << 4+4*i+2 << " with yerrorbars ls 1 lw 2 notitle,\\" << endl;
			fout << "'../" << tname << "' using " << 2 << ":" << 3+4*i << " with lines ls 2 lw 2 notitle" << endl;
		}
	}
	*/
	
	auto content = create_sim_study_file(graph_list);
	op.init(input);
	op.create_sim_study(tor_dir+"output.bici",content);
	
	cout << endl << "RESULTS: In directory '" << tor_dir << "'." << endl;
	cout << endl << "BICI-SCRIPT: File '" << tor_dir << "output.bici'." << endl;
	cout << endl << "PLOT: Gnuplot can be used to plot results. Go to the 'gp' sub-directory and type 'gnuplot gp.txt' to generate graphs and 'ps2pdf gp.ps gp.pdf' to convert to pdf." << endl;
}


/// Returns a header for a gp file
string SimStudy::gp_header() const
{
	stringstream ss;
	ss << "set style line 1 lt 1 lc rgb '#000000' lw 4" << endl;
	ss << "set style line 2 lt 1 dt 3 lc rgb '#0000ff' lw 4" << endl;
	ss << "set datafile separator ','" << endl;
	ss << "set terminal postscript enhanced color font ',24' dl 3" << endl;
	ss << "set output 'gp_single.ps'" << endl;
	ss << "set bar 2" << endl;

	return ss.str();
}


/// Returns a header for a gp file
string SimStudy::gp_header_multi() const
{
	stringstream ss;
	ss << "set style line 1 lt 1 lc rgb '#000000' lw 2" << endl;
	ss << "set style line 2 lt 1 dt 3 lc rgb '#0000ff' lw 2" << endl;
	ss << "set datafile separator ','" << endl;
  ss << "set terminal postscript  portrait  enhanced color font ',12' dl 1.5" << endl;
	ss << "set output 'gp.ps'" << endl;
	ss << "set bar 1" << endl;
	ss << "set multiplot layout 3,2 rowsfirst margins 0.1,0.9,0.1,0.9 spacing 0.1" << endl;

	return ss.str();
}


/// Converts label into what can be used in gnuplot
string SimStudy::convert_label(string name) const 
{
	name = replace(name,"\\alpha","{/Symbol a}");  
	name = replace(name,"\\beta","{/Symbol b}");  
	name = replace(name,"\\gamma","{/Symbol g}"); 
	name = replace(name,"\\Gamma","{/Symbol G}"); 
	name = replace(name,"\\delta","{/Symbol d}"); 
	name = replace(name,"\\Delta","{/Symbol D}"); 
	name = replace(name,"\\epsilon","{/Symbol-Oblique e}"); 
	name = replace(name,"\\eta","{/Symbol-Oblique h}"); 
	name = replace(name,"\\Eta","{/Symbol-Oblique H}"); 
	name = replace(name,"\\theta","{/Symbol-Oblique q}");
	name = replace(name,"\\lambda","{/Symbol-Oblique l}");
	name = replace(name,"\\mu","{/Symbol m}"); 
	name = replace(name,"\\omega","{/Symbol-Oblique w}");
	name = replace(name,"\\pi","{/Symbol p}"); 
	name = replace(name,"\\sigma","{/Symbol s}"); 
	name = replace(name,"\\Omega","{/Symbol W}"); 
	name = replace(name,"\\phi","{/Symbol-Oblique f}");
	name = replace(name,"\\Phi","{/Symbol-Oblique F}");
	name = replace(name,"\\zeta","{/Symbol z}"); 
	
	name = replace(name,"\\Theta","{/Symbol-Oblique Q}");
	name = replace(name,"\\kappa","{/Symbol k}"); 
	name = replace(name,"\\Lambda","{/Symbol L}"); 
	name = replace(name,"\\iota","{/Symbol i}"); 
	name = replace(name,"\\nu","{/Symbol n}"); 
	name = replace(name,"\\xi","{/Symbol x}"); 
	name = replace(name,"\\Xi","{/Symbol X}"); 
	name = replace(name,"\\Pi","{/Symbol P}"); 
	name = replace(name,"\\rho","{/Symbol r}"); 
	name = replace(name,"\\tau","{/Symbol t}"); 
	name = replace(name,"\\omicron","{/Symbol o}"); 
	name = replace(name,"\\upsilon","{/Symbol u}"); 
	name = replace(name,"\\psi","{/Symbol y}"); 
	name = replace(name,"\\Psi","{/Symbol Y}"); 
	name = replace(name,"\\chi","{/Symbol c}"); 
	name = replace(name,"\\Chi","{/Symbol C}"); 
	
	auto spl = split(name,'^');
	if(spl.size() == 2){
		name = spl[0]+"^{"+spl[1]+"}";
	}
	return name;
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
	te =  trim(remove_quote(te));
	
	auto spl = split(te,',');
	
	if(spl.size() > 2) alert_input("The 'stop-extinction' definition '"+te+"' is not recognised");
	
	auto tra = spl[0];

	auto spl2 = split(tra,'>');
	if(spl2.size() != 2) alert_input("The 'stop-extinction' transition '"+tra+"' is not recognised");
	if(!end_str(spl2[0],"-")) alert_input("The 'stop-extinction' transition '"+tra+"' is not recognised");	
	
	ExtinctInfo ei;
	ei.on = true;
	ei.trans = tra;
	ei.comp_i = trim(spl2[0].substr(0,spl2[0].size()-1));
	ei.comp_f = trim(spl2[1]);

	if(spl.size() == 2){
		auto num_str = spl[1];
		auto num = number(num_str);
		if(num == UNSET) alert_input("The 'stop-extinction' transition number '"+num_str+"' is not recognised");
		if(num <= 0) alert_input("The 'stop-extinction' transition number '"+num_str+"' must be positive");
		if(num != (int) num) alert_input("The 'stop-extinction' transition number '"+num_str+"' must be an integer");
		
		ei.min_trans = num;
	}
	else{
		ei.min_trans = 4;
	}

	return ei;
}
