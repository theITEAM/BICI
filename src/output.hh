#pragma once

#include <string>
#include <sstream>
#include <iostream>
#include <fstream>
#include <vector>

using namespace std;

#include "input.hh"
#include "model.hh"
#include "state.hh"
#include "struct.hh"
#include "mpi.hh"

class Output                               // Stores information about the data
{
	public:
		string datadir;                        // The data directory
		string diagdir;                        // The diagnostics directory (within data folder)
		string sampledir;                      // The samples directory (within data folder)
		string sampledir_rel;                  // The samples directory relative to data folder
		
		vector <TerminalInfo> terminal_info;   // Stores information about proposals
		
		vector <double> timer;                 // General purpose timers
		
		vector <string> all_files;             // A list of all files used 
		
		Output(const Model &model, Mpi &mpi, bool sup = false);
		void init(const Input &input);
		void summary(const Model &model) const;
		void prop_summary(string te) const;
		string print_affect_like(const AffectLike &al) const;
		void data_summary(const Model &model) const;
		void clear();
		void remove_double_space();
		void erase_command(unsigned int i);
		void delete_command(string name, unsigned int li, bool check);
		void delete_commands(string type, const vector <string> &list, bool no_question);
		void delete_lines(const vector <string> &list);
		LinesRaw new_lr(string st) const;
		unsigned int lr_find(unsigned int line_num) const;
		bool directory_exist(const string &path) const;
		void ensure_directory(const string &path) const;
		void print_initc(const vector <InitCondValue> &initc) const;
		//void updated_file(string file);
		void constants(string file);
		string to_str(double num) const;
		void param_sample(unsigned int s, unsigned int chain, State &state);
		void param_sample(const Particle &part);
		vector < vector <double> > get_param_from_table_row(const vector <string> &row, const vector <unsigned int> &stat_out_col) const;
		string param_output(const Particle &part, const vector < vector <double> > &value) const;
		void state_sample(unsigned int s, unsigned int chain, State &state);
		void state_sample(const Particle &part);
		string state_output(const Particle &part,	vector <string> &ind_key, Hash &hash_ind) const;
		string get_ind_name(const Individual &ind, vector <string> &ind_key, Hash &hash_ind) const;
		string trace_init() const;
		string ic_output_head() const;
		string ic_output(const Particle &part) const;
		void set_inference_prop(double value, string tag, double def);
		void set_diagnostics(unsigned int ch, string diag);
		void set_proposal_warning(unsigned int ch, string te);
		void copy(string file);
		vector < vector < vector <Average> > > setup_ie_average(bool &pred_acc_on) const;
		void update_ie_average(vector < vector < vector <Average> > > &ie_average, const vector <Particle> &part) const;
		bool genetic_not_converged(const vector <Particle> &part) const;
		void create_sim_study(string file, string content);
		void print_lines_raw(string file, ofstream &fout) const;
		void end(string file, unsigned int total_cpu);
		vector <Particle> get_part_chain(unsigned int chain, vector <Particle> &part) const;
		void clear_part(Particle &pa) const;
		string print_obs_data(unsigned int p, const vector <ObsData> &obs) const;
		void print_individuals(unsigned int N, unsigned int p, const State &state) const;
		void final_time(double cpu_time, double op_cpu_time) const;
		void final_memory_usage() const;
		void insert_command(string name, unsigned int p, string insert_pl, string insert_bef, string line, string content, string file, bool &replace_data);
		string get_effective_sample_size(vector <double> vec) const;
		string get_Gelman_Rubin_statistic(const vector < vector <double> > &cha) const;
		void change_sim_value(string param_name, double value);
		string table(const Table &tab) const;
		void profile_memory() const;
				
	private:
		vector < vector <double> > param_value_from_vec(const Particle &pa) const;
		void infection_info(const IndInfFrom &iif, unsigned int p, const Particle &part, stringstream &ss,	vector <string> &ind_key, Hash &hash_ind) const;
		string generate_state_head(const vector <string> &ind_key) const;
		string output_param(const vector < vector <double> > &value) const;
		vector < vector <double> > param_value_from_value() const;
		string transtype_text(TransType type) const;
		void number_part(vector <Particle> &part) const;
		void output_trace(unsigned int ch, const vector <Particle> &part, vector < vector < vector < vector <double> > > > &param_samp, ofstream &fout) const;
		string get_file_name(string root, unsigned int ch, unsigned int nchain, string end) const;
		string param_stat(unsigned int th, unsigned int i, const vector < vector < vector < vector <double> > > > &param_samp, vector <Warn> &ESS_warn, vector <Warn> &GR_warn) const;
		double get_correlation(const vector <double> &vecA, const vector <double> &vecB) const;
		void output_param_statistics(const vector < vector < vector < vector <double> > > > &param_samp, ofstream &fout, vector <string> &final_warning) const;
		void output_pred_acc(const vector < vector < vector <Average> > > &ie_average, ofstream &fout) const;
		void output_prop_info(ofstream &fout) const;
		void output_state(unsigned int ch, const vector <Particle> &part, ofstream &fout) const;
		string compress_content(string &content) const;
		void output_trans_diag(unsigned int ch, const vector <TransDiagSpecies> &trans_diag, ofstream &fout) const;
		void add_warning(string err_msg, ofstream &fout) const;
		void output_add_ind_warning(vector <string> &final_warning) const;
		void output_spline_out_warning(vector <string> &final_warning) const;
		void output_generation(const vector <Particle> &part, ofstream &fout) const;
		void output_diagnostic(const vector <Diagnostic> &diagnostic, bool &alg_warn_flag,ofstream &fout) const;
		vector <TransDiagSpecies> trans_diag_init() const;
		void trans_diag_add(vector <TransDiagSpecies> &trans_diag, const vector <Particle> &part) const;
		string generation_average(string head, string content) const;
		string get_tag_value(const TagRange &tag) const;
		TagRange get_next_tag(unsigned int i, string tag) const;
		string create_filename(string root);
		
		vector <LinesRaw> lines_raw;    
	
		vector <Particle> param_store;
		vector <Particle> state_store;
		vector <Diagnostic> diagnostic_store;
		vector <Diagnostic> proposal_warning_store;
		
		vector <StatOut> stat_out;         
		
		bool sup;                              // Determines if output is supressed
		
		const Model &model;	
		Mpi &mpi;	
};

