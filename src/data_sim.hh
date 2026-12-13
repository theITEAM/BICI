#pragma once

#include <vector>

using namespace std;

#include "struct.hh"
#include "model.hh"
#include "output.hh"

class DataSim                              // Simulates data from state
{	
	public:
		vector <ParamValPrior> param_val_prior;
			
		DataSim(Model &model, Output &output, bool sup_=false);
		void run(string data_sim_line, unsigned int sim_sel, bool &replace_data);
		void add_param_val_prior();
		void check_replace(bool replace_data) const;
		void del(string data_sim_line);
		void show() const;
		void clear(string data_sim_line, bool no_question);
		//void clear_inf_data();
		void compress();
		void decompress();
		
	private:
		CommandLine line;
		string tag_find;
		string data_sim_line_store;
		
		void set_tag_value(string st, string val);
		string get_tag_value(string st);
		void cannot_find_tag() const;
		void warning(string msg) const;
		void error(string msg) const;
		unsigned int option_error(string na, string te, const vector <string> &pos, const vector <unsigned int> &conv) const;
		void init_pop_sim(unsigned int p, const State &state, Table &tab);
		string source_description(const Species &sp, const DataSource &so) const;
		vector <DataRef> get_data_list() const;
		vector <double> get_times();
		string get_frac();
		ObsModel load_obs_model();
		Stratify get_stratify(const Filter &cf, unsigned int p) const;
		vector <double> get_comp_prob(const Filter &cf, double tdiv, unsigned int cl_sel, unsigned int p) const;
		void set_filt_strat(unsigned int com, Filter &cf, Stratify strat, unsigned int p) const;
		double obs_model_sample(double mean, const ObsModel &om) const;
		vector <double> get_tr_prob(const vector <string> &trans_filt, double tdiv) const;
		void add_ind_sim(unsigned int p, const State &state, Table &tab);
		void copy_from_sim(unsigned int p, string st, Command cname, Table &tab) const;
		void forced_trans_sim(unsigned int p, string st, Command cname, Table &tab, vector <Tag> &tags) const;
		double calculate_fraction(string fr_str, double tdiv) const;
		void comp_data_sim(unsigned int p, const State &state, Table &tab);
		void trans_data_sim(unsigned int p, const State &state, Table &tab);
		void test_data_sim(unsigned int p, const State &state, Table &tab);
		void pop_data_sim(unsigned int p, const State &state, Table &tab);
		void pop_trans_data_sim(unsigned int p, const State &state, Table &tab);
		void ind_effect_data_sim(unsigned int p, const State &state, Table &tab);
		void ind_group_data_sim(unsigned int p, const State &state, Table &tab);
		void genetic_data_sim(const State &state, Table &tab);
		void waifw_data_sim(const State &state, Table &tab);
		void mutate_seq(unsigned int num, vector <unsigned int> &seq) const;
		bool check_valid_param_name(string name);
		void get_obs_param(string &ta, bool substitute, bool not_add=false);
		vector <double> get_spline(const vector <double> &knot_times, const vector <double> &knot_values, SplineType spline) const;
		double get_const_eqn(string ta);
		bool wildcard_match(const string &name, string filt) const;
		bool wildcard_match2(const string &name, const vector <string> &spl, bool root) const;
		vector < vector < vector <double> > > get_ind_times(const State &state);
		void print_inf_node(const vector <InfNode> &inf_node, const State &state) const;
		double calculate_equation_zero_one(string te, double tdiv, string &err) const;
		double calculate_equation(string te, double tdiv, string &err) const;
		
		bool sup;                              // Determines if output is supressed
		
		Model &model;
		Output &output;
};
