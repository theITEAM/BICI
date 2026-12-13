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
		void setup(string spec_file, ExtFactor ext_factor, string file, int argc, char** argv);
		void result(string spec_file, ExtFactor ext_factor, bool no_question, string file, int argc, char** argv);
		SpecInfo load_spec_info(string spec_file, string file, int argc, char** argv);
		void tornado_setup(const SpecInfo &si, ExtFactor ext_factor, string file);
		void combine_rep(vector <SimStudyRun> &sim_study_run, unsigned int rep_num, bool rep_mean_uncertainty) const;
		void consistent_row(vector <SimStudyRun> &sim_study_run) const;
		string us(double val) const;
		void tornado_result(const SpecInfo &si, ExtFactor ext_factor, bool no_question, string file);
		bool generate_pred_acc_table(string file_res, unsigned int kk, const vector <SimStudyRun> &sim_study_run, const SpecInfo &si) const;
		void create_final_results(const vector <Graph> &graph_list, string out_dir, const SpecInfo &si, const Input &input, Output &op);
		void check_output_dir(string st) const;
		void scan_setup(const SpecInfo &si, ExtFactor ext_factor, string file);
		bool is_log(const SpecInfo &si, vector <Stat> &stat) const;
		void check_completed(string run_dir, string op_dir, vector <SimStudyRun> &sim_study_run, bool para) const;
		void add_param_name(const SpecInfo &si,ofstream &fout) const;
		void add_param_value(const SpecInfo &si, const SimStudyRun &ssr, ofstream &fout) const;
		GraphRange get_table_range(const Table &tab, unsigned int col1, unsigned int col2, unsigned int col3, unsigned int col_true) const;
		string get_heading(const Table &tab, unsigned int col) const;
		string get_red_shade(double f) const;
		string get_blue_shade(double f) const;
		void scan_result(const SpecInfo &si, ExtFactor ext_factor, bool no_question, string file);
		void check_param(SimStudyParam param, const Model &model) const;
		void alter_param(const SimStudyParam &param, SimStudyRun &ssr, double value, Output &output) const;
		void scan2d_setup(const SpecInfo &si, ExtFactor ext_factor, string file);
	
	private:
		bool is_tt_stat(string na) const;
		double get_param_value(string na, const Model &model_base) const;
		void delete_files(const Model &model, Output &output, string tor_dir, string run_dir, string op_dir, string spec_file);
		
		ParamRef get_param_ref(string na, const Model &model) const;
		vector <SimStudyRun> get_sim_study_run(const SpecInfo &si, string run_dir, const vector <string> &data_sim_lines) const;
		void create_script_file(string file, unsigned int b, unsigned int block, vector <unsigned int> list, const vector <SimStudyRun> &sim_study_run, string code, unsigned int ncore_inf, string op_dir, const SpecInfo &si) const;
		void run_sim_data(const SpecInfo &si, string op_dir, vector <SimStudyRun> &sim_study_run, unsigned int ncore_inf, ExtFactor ext_factor) const;
		ExtinctInfo load_extinction(string te) const;
		Graph create_graph(string sec_title, string title, string x_label, string y_label, double xmin, double xmax, double ymin, double ymax, double zmin, double zmax) const;
		string create_sim_study_file(const vector <Graph> &graph, string dir, const SpecInfo &si) const;
		string num_str(double val) const;
		string get_scan_na(const SpecInfo &si) const;
		vector <double> get_parameter_values(const vector <string> &param_vec, const SpecInfo &si, const Model &model) const;
};
