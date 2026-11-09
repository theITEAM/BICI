#pragma once

#include <string>
#include <sstream>
#include <iostream>
#include <fstream>

using namespace std;

#include "model.hh"
#include "output.hh"
#include "mpi.hh"

class SimStudy                                // Stores information about the model
{
	public:
		SimStudy();
		SpecInfo load_spec_info(SpecInfoType type, string spec_file);
		void tornado_setup(string spec_file, ExtFactor ext_factor, string file);
		vector <Table> consistent_row(const vector <Table> &list) const;
		string us(double val) const;
		void tornado_result(string spec_file, ExtFactor ext_factor, bool no_question, string file);
		void check_suffix(string st) const;
		void scan_setup(string spec_file, ExtFactor ext_factor, string file);
		bool is_log(const SpecInfo &si, vector <Stat> &stat) const;
		void scan_result(string spec_file, ExtFactor ext_factor, bool no_question, string file);
		
	private:
		string gp_header() const;
		string gp_header_multi() const;
		string convert_label(string name) const;
		bool is_tt_stat(string na) const;
		double get_param_value(string na, const Model &model_base) const;
		void delete_files(const Model &model, Output &output, string tor_dir, string run_dir, string op_dir, string spec_file);
		
		ParamRef get_param_ref(string na, const Model &model) const;
		vector <SimStudyRun> get_sim_study_run(unsigned int n, string run_dir, const vector <string> &data_sim_lines) const;
		void run_sim_data(string name, string op_dir, bool para_run, const vector <SimStudyRun> &sim_study_run, unsigned int ncore_inf, ExtFactor ext_factor, string file, string com, string spec_file, const ExtinctInfo &extinct_info, string suffix) const;
		ExtinctInfo load_extinction(string te) const;
		Graph create_graph(string x_label, string y_label, double xmin, double xmax, double ymin, double ymax) const;
		string create_sim_study_file(const vector <Graph> &graph) const;
		string num_str(double val) const;
		void add_gnuplot(const Graph &gr, ofstream &fout) const;
		string get_scan_na(const SpecInfo &si) const;
		vector <double> get_parameter_values(const vector <string> &param_vec, const SpecInfo &si, const Model &model) const;
};
