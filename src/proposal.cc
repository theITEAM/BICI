/// Implements MCMC proposals

#include <string>
#include <sstream>
#include <iostream>
#include <fstream>
#include <cmath>
#include <math.h>
#include <algorithm>
#include <iomanip>

using namespace std;

#include "proposal.hh"
#include "ind_ev_sampler.hh"
#include "utils.hh"
#include "matrix.hh"

Proposal::Proposal(PropType type_, vector <unsigned int> vec, const Model &model, const Output &output, double w,  const BurnInfo &burn_info) : model(model), output(output), burn_info(burn_info)
{	
	timer.resize(PROPTIMER_MAX,0);

	spec_precalc_after.hash.off();
	spec_precalc_tv_after.hash.off();
	
	type = type_;
	prop_weight = w;
	number = 0;
	
	regraft_obs_type = RG_NOT_SET;
	
	name = "PROPOSAL "+prop_type_str(type)+" ";

	auto win = (unsigned int)(model.details.T/10); if(win == 0) win = 1;
	loc_samp.win = win;
	
	p_prop = UNSET;
	cl_prop = UNSET; 
	c_prop = UNSET;     

	switch(type){
	case LOG_PARAM_PROP: case LOG_MBP_PROP: log_trans = true; break;
	default: log_trans = false; break;
	}
	
	on = true;
	
	N = 0;
	
	switch(type){
	case IND_OBS_SWITCH_ENTER_SOURCE_PROP:
		p_prop = vec[0];
		break;
		
	case IND_OBS_SWITCH_LEAVE_SINK_PROP:
		p_prop = vec[0];
		break;
		
	case CORRECT_OBS_TRANS_PROP: 
		p_prop = vec[0];
		all_events_correct = false;
		break;
		
	case PAR_EVENT_FORWARD_PROP: case PAR_EVENT_FORWARD_SQ_PROP:
	case PAR_EVENT_BACKWARD_SQ_PROP:
		p_prop = vec[0];
		param_list.push_back(vec[1]);
		tr_change.resize(model.species[p_prop].tra_gl.size(),false);
		cl_prop = UNSET;
		for(auto k = 2u; k < vec.size(); k++){
			auto tr = vec[k];
			const auto &tra = model.species[p_prop].tra_gl[tr];
			if(cl_prop == UNSET) cl_prop = tra.cl;
			else{
				if(cl_prop != tra.cl) emsg("Different classifications");
			}
			tr_change[tr] = true;
		}		
			
		initialise_variables();                 // Initialises the basic sampling variables
	
		get_dependency();                       // Gets how other parameter and priors are affect by change
	
		calculate_spec_precalc();               // Finds how precalculation is updated 
		
		get_affect_like();                      // Gets how the likelihood is altered under the change
	
		si = 0.1;
		break;
		
	case TRANS_TREE_PROP: case LOCAL_TRANS_TREE_PROP:
	case MAXIMISE_GEN_OBS_PROP: case LOCAL_MAXIMISE_GEN_OBS_PROP:
	case TRANS_TREE_SWAP_INF_EV_PROP:
	case TRANS_TREE_SWAP_INF_EV_PROP2:
		break;
	
	case TRANS_TREE_SWAP_INF_PROP:
		si = 0.1;
		break;

	case TRANS_TREE_MUT_PROP: case TRANS_TREE_MUT_ORIGIN_PROP:
		si = 1;
		break;

	case TRANS_TREE_MUT_SAMPLE_PROP:
		break;
		
	case TRANS_TREE_MUT_LOCAL_PROP:
		gen_mut_info.resize(GEN_UPDATE_MAX);
		break;
		
	case PARAM_PROP: case DIRECT_SAMPLE_PROP:              // Parameter proposals
	case LOG_PARAM_PROP: case BERNOULLI_PROP:   
	case DET_PARAM_PROP: case DET_LOG_PARAM_PROP: case DET_BERNOULLI_PROP:
	case MBP_PROP: case LOG_MBP_PROP: case MBP_BERNOULLI_PROP: 
	case IE_VAR_PROP: case IE_COVAR_PROP: case IE_VAR_CV_PROP: 
		if(type == IE_VAR_PROP){
			if(vec.size() != 3) emsg("ert");
			p_prop = vec[1]; ie_prop = vec[2];
			vec.resize(1);
		}
		
		if(type == IE_COVAR_PROP){
			if(vec.size() != 5) emsg("ert");
			p_prop = vec[1]; 
			ind_eff_group_ref.ieg = vec[2];
			ind_eff_group_ref.i = vec[3];
			ind_eff_group_ref.j = vec[4];
			vec.resize(1);
		}
		
		if(type == IE_VAR_CV_PROP){
			p_prop = vec[1]; ie_prop = vec[2];
			vec.erase(vec.begin()+1,vec.begin()+3);
		}

		param_list = vec;
		
		initialise_variables();                 // Initialises the basic sampling variables
	
		get_dependency();                       // Gets how other parameter and priors are affect by change
	
		calculate_spec_precalc();               // Finds how precalculation is updated 

		get_affect_like();                      // Gets how the likelihood is altered under the change
		break;
		
	case IND_EVENT_TIME_PROP:                 // Individual event time proposals
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		
		initialise_ind_variable();              // Initialises sampling variables for individual proposals
		break;
	
	case IND_EVENT_RESAMPLE_PROP:             // Individual event time resample
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		initialise_ind_variable(); 
		break;
		
	case IND_MULTI_EVENT_PROP:                 // Individual multi event time proposals
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		
		initialise_ind_variable();              // Initialises sampling variables for individual proposals
		break;
	
	case IND_EVENT_ALL_PROP:                 // Individual event time proposals for all events
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		
		initialise_ind_time_sampler();         // Initialises sampling variables for individuals
		break;
		
	case IND_LOCAL_PROP:                      // Individual event time proposals
		if(vec.size() != 2) emsg("error vec num");
		p_prop = vec[0]; cl_prop = vec[1];
		
		initialise_swap_variable();             // Initialises sampling variables for swap proposals
		break;
	
	case IND_OBS_RESIM_PROP:  
		{
			if(vec.size() != 1) emsg("error vec num");
			p_prop = vec[0];
			ntr = 0; nac = 0; nfa = 0;
			
			auto N = model.species[p_prop].nindividual_in;
			ind_sim_prob.resize(N);
			for(auto &va : ind_sim_prob){
				va.ntr = PROP_SIM_NAC_INIT; va.nac = PROP_SIM_NAC_INIT; va.prob = 1;
				va.done = false;
			}
		}
		break;
		
	case IND_OBS_SAMP_PROP:                   // Individual proposals
	case IND_OBS_RESIM_SINGLE_PROP:  
		{
			if(vec.size() != 1) emsg("error vec num");
			p_prop = vec[0];
			ntr = 0; nac = 0; nfa = 0;
			
			const auto &sp = model.species[p_prop];
			auto N = sp.nindividual_in;
			auto K = sp.ncla;
			ind_sim_prob_cl.resize(N);
			for(auto i = 0u; i < N; i++){
				ind_sim_prob_cl[i].resize(K);
				for(auto cl = 0u; cl < K; cl++){
					auto &va = ind_sim_prob_cl[i][cl];
					va.ntr = PROP_SIM_NAC_INIT; va.nac = PROP_SIM_NAC_INIT; va.prob = 1;
					va.done = false;
				}
			}
		}
		break;
		
	case IND_UNOBS_RESIM_PROP:         
	case IND_ADD_REM_PROP:    
	case IND_ADD_REM_TT_PROP:  	
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		ntr = 0; nac = 0; nfa = 0; si = 5; 
		break;
		
	case MBPII_PROP:
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		ntr = 0; nac = 0; si = 1;
		mbp_population_affect();
		break;
		
	case MBP_IC_POP_PROP:
		if(vec.size() != 3) emsg("error vec num");
		p_prop = vec[0];
		cl_prop = vec[1];
		c_prop = vec[2];
		ntr = 0; nac = 0; si = 10;
		mbp_population_affect();
		break;
		
	case MBP_IC_POPTOTAL_PROP:
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		cl_prop = UNSET;
		c_prop = UNSET;
		ntr = 0; nac = 0; si = 10;
		mbp_population_affect();
		break;
		
	case MBP_IC_RESAMP_PROP:
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		ntr = 0; nac = 0; si = 1;
		mbp_population_affect();
		break;
		
	case DET_IC_POP_PROP:
		if(vec.size() != 3) emsg("error vec num");
		p_prop = vec[0];
		cl_prop = vec[1];
		c_prop = vec[2];
		ntr = 0; nac = 0; si = 10;
		break;
		
	case DET_IC_POPTOTAL_PROP:
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		cl_prop = UNSET;
		c_prop = UNSET;
		ntr = 0; nac = 0; si = 10;
		break;
		
	case DET_IC_RESAMP_PROP:
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		ntr = 0; nac = 0; si = 1;
		break;
		
	case INIT_COND_FRAC_PROP:
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		ntr = 0; nac = 0; 
		break;
		
	case IE_PROP:                            // Individual proposals
		if(vec.size() != 2) emsg("error vec num");
		p_prop = vec[0];
		ie_prop = vec[1];
		ntr = 0; nac = 0; si = 1;
		break;
		
	case POP_ADD_REM_LOCAL_PROP:
		loc_samp.tr_list = vec; loc_samp.tr_list.pop_back();
		p_prop = vec[vec.size()-1];
		ntr = 0; nac = 0;
		break;
		
	case POP_MOVE_LOCAL_PROP:
		if(vec.size() != 1) emsg("error vec num");
		p_prop = vec[0];
		ntr = 0; nac = 0;
		break;
	
	case POP_IC_LOCAL_PROP:
		{
			if(vec.size() != 1) emsg("error vec num");
			p_prop = vec[0];
			ntr = 0; nac = 0;
			auto N = model.species[p_prop].tra_gl.size();
			loc_samp.tr_ic.init(N);
		}
		break;
		
	case POP_END_LOCAL_PROP:
		{
		if(vec.size() != 1) emsg("error vec num");
			p_prop = vec[0];
			ntr = 0; nac = 0;
			auto N = model.species[p_prop].tra_gl.size();
			loc_samp.tr_ic.init(N);
		}
		break;
		
	case POP_SINGLE_LOCAL_PROP:
		{
			if(vec.size() != 1) emsg("error vec num");
			p_prop = vec[0];
			ntr = 0; nac = 0;
			auto T = model.details.T;
			auto ntr = model.species[p_prop].tra_gl.size();
			loc_samp.tr_samp.init(ntr,T);
		}
		break;
		
	case POP_IC_PROP:
		{
			if(vec.size() != 1) emsg("error vec num");
			p_prop = vec[0];
			ntr = 0; nac = 0;
			auto C = model.species[p_prop].comp_gl.size();
			loc_samp.comp_ic.init(C);
		}
		break;
		
	case POP_IC_SWAP_PROP:
		{
			if(vec.size() != 1) emsg("error vec num");
			p_prop = vec[0];
			ntr = 0; nac = 0;
			auto C = model.species[p_prop].comp_gl.size();
			loc_samp.comp_ic.init(C);
		}
		break;
	}
	
	plot_index = 0;
	
	//set_omega_check();
	set_ieg_check_pri();
	
	set_prop_prob_value();
}


/// Sets the value for prop_prob
void Proposal::set_prop_prob_value()
{
	prop_prob = set_prop_prob();
}


/// Initialises basic sampling variables
void Proposal::initialise_variables()
{
	N = param_list.size();
	
	name += " for: ";
	for(auto j = 0u; j < N; j++){
		if(j != 0) name += ",";
		name += model.param_vec_name(param_list[j]);
	}
	
	ntr = 0; nac = 0; si = 1;
	M.resize(N);
	for(auto j = 0u; j < N; j++) M[j].resize(N,UNSET);
}


/// Works out how to update precalculation
void Proposal::calculate_spec_precalc()
{
	auto param_list_tot = param_list;
	
	vector <unsigned int> pv_time_dep_list;
	
	// For dependent parameters
	dependent_spec_precalc.resize(dependent.size());
	for(auto k = 0u; k < dependent.size(); k++){
		auto th = dependent[k];
		if(model.param_vec[th].reparam_time_dep) pv_time_dep_list.push_back(th);
			
		//param_list_tot.push_back(th);
		dependent_spec_precalc[k] = model.param_vec[th].spec_precalc_before;
		dependent_spec_precalc[k].hash.off();
	}
	
	spec_precalc_tv_after = model.precalc_eqn.combine_pv_spec_precalc(pv_time_dep_list);
	
	spec_precalc_after = model.precalc_eqn.combine_pv_spec_precalc_remove(param_list_tot,spec_precalc_tv_after);
	
	if(false){
		cout << "PROPOSAL PRECALC " << name << endl;
		model.print_spec_precalc("After",spec_precalc_after);
	}
}


/// Removes any precalculations already done
vector <unsigned int> Proposal::remove_precalc_done(const vector <unsigned int> &list_precalc, vector <bool> &mapl) const
{
	vector <unsigned int> list_precalc_new;
	for(auto i : list_precalc){
		
		if(mapl[i] == false){
			list_precalc_new.push_back(i);
			mapl[i] = true;
		}			
	}
	
	return list_precalc_new;
}


/// Prints information about the sampler
string Proposal::print_info() const
{
	stringstream ss;

	ss << "<<<<<<< ";
	ss << "prob: " << prop_prob << " ";
	switch(type){
	case TRANS_TREE_PROP:
		ss << "TRANSMISSION TREE SAMPLER";	
		break;
		
	case LOCAL_TRANS_TREE_PROP:
		ss << "LOCAL TRANSMISSION TREE SAMPLER";	
		break;
		
	case MAXIMISE_GEN_OBS_PROP:
		ss << "MAXIMISE GENETIC OBSERVATION TREE SAMPLER";	
		break;
		
	case LOCAL_MAXIMISE_GEN_OBS_PROP:
		ss << "LOCAL MAXIMISE GENETIC OBSERVATION TREE SAMPLER";	
		break;
		
	case TRANS_TREE_SWAP_INF_PROP:
		ss << "TRANSMISSION TREE SWAP INF SAMPLER";	
		break;
		
	case TRANS_TREE_SWAP_INF_EV_PROP:
		ss << "TRANSMISSION TREE SWAP INF EV SAMPLER (selected by number)";	
		break;
		
	case TRANS_TREE_SWAP_INF_EV_PROP2:
		ss << "TRANSMISSION TREE SWAP INF EV SAMPLER (selected by time)";	
		break;
		
	case TRANS_TREE_MUT_PROP:
		ss << "TRANSMISSION TREE MUTATION NUMBER SAMPLER";	
		break;
		
	case TRANS_TREE_MUT_ORIGIN_PROP:
		ss << "TRANSMISSION TREE ORIGIN MUTATION NUMBER SAMPLER";	
		break;
	
	case TRANS_TREE_MUT_SAMPLE_PROP:
		ss << "TRANSMISSION TREE SAMPLE MUTATION NUMBER SAMPLER";	
		break;
		
	case TRANS_TREE_MUT_LOCAL_PROP:
		ss << "TRANSMISSION TREE LOCAL MUTATION NUMBER SAMPLER";	
		break;
		
	case PARAM_PROP: case DIRECT_SAMPLE_PROP:
	case LOG_PARAM_PROP: case BERNOULLI_PROP: 
	case DET_PARAM_PROP: case DET_LOG_PARAM_PROP: case DET_BERNOULLI_PROP:
	case MBP_PROP: case LOG_MBP_PROP: case MBP_BERNOULLI_PROP: 
	case IE_VAR_PROP: case IE_COVAR_PROP: case IE_VAR_CV_PROP: 
		{
			switch(type){
			case PARAM_PROP: ss << "PARAMETER SAMPLER for "; break;
			case DIRECT_SAMPLE_PROP: ss << "DIRECT PARAMETER SAMPLER for "; break;
			case LOG_PARAM_PROP: ss << "LOG-PARAMETER SAMPLER for "; break;
			case BERNOULLI_PROP: ss << "BERNOULLI SAMPLER for "; break;
			case DET_PARAM_PROP: ss << "DET-PARAMETER SAMPLER for "; break;
			case DET_LOG_PARAM_PROP: ss << "LOG-DET-PARAMETER SAMPLER for "; break;
			case DET_BERNOULLI_PROP: ss << "DET-BERNOULLI SAMPLER for "; break;
			case MBP_PROP: ss << "MBP SAMPLER for "; break;
			case LOG_MBP_PROP: ss << "LOG-MBP SAMPLER for "; break;
			case MBP_BERNOULLI_PROP: ss << "MBP BERNOULLI SAMPLER for "; break;
			case IE_VAR_PROP: ss << "IE VAR SAMPLER for "; break;
			case IE_COVAR_PROP: ss << "IE COVAR SAMPLER for "; break;
			case IE_VAR_CV_PROP: ss << "IE VAR CV SAMPLER for "; break;
			default: emsg("Option error"); break;
			}
			
			{
				string str = ""; 
				for(auto th : param_list) str +=  model.param_vec_name(th)+", ";
				ss << "param: " << trunc(str) << " ";
			}
			
			if(dependent.size() > 0){
				string str = ""; 
				for(auto th : dependent) str += model.param_vec_name(th)+", ";
				ss << "dependent: " << trunc(str);
			}
			
			if(pop_change_info.omega_affect.size() > 0){
				ss << " omega: ";
				for(const auto &omr : pop_change_info.omega_affect){
					ss << model.species[omr.p].ind_eff_group[omr.g].name << ",";
				}
				ss << "  ";
			}
			
			if(pop_change_info.exp_fe_ref.size() > 0){
				ss << " exp_fe: ";
				for(const auto &rf : pop_change_info.exp_fe_ref){
					ss << model.species[rf.p].fix_effect[rf.f].name << ",";
				}
				ss << "  ";
			}
			
			if(pop_change_info.exp_ie_ref.size() > 0){
				ss << " exp_ie: ";
				for(const auto &rf : pop_change_info.exp_ie_ref){
					ss << model.species[rf.p].ind_effect[rf.e].name << ",";
				}
				ss << "  ";
			}
			
			if(pop_change_info.pop_affect.size() > 0){
				ss << " pop: ";
				for(auto val : pop_change_info.pop_affect){
					ss << val << ",";
				}
				ss << "  ";
			}
			
			if(pop_change_info.popcombw_affect.size() > 0){
				ss << " popcombw: ";
				for(auto val : pop_change_info.popcombw_affect){
					ss << val << ",";
				}
				ss << "  ";
			}
			
			if(pop_change_info.popcomb_affect.size() > 0){
				ss << " popcomb: ";
				for(auto val : pop_change_info.popcomb_affect){
					ss << val << ",";
				}
				ss << "  ";
			}
		}
		break;
		
	case PAR_EVENT_FORWARD_PROP:
		{
			ss << "INDIVIDUAL forward joint parameter event for species " << model.species[p_prop].name;
		}
		break;
		
	case PAR_EVENT_FORWARD_SQ_PROP:
		{
			ss << "INDIVIDUAL forward squash joint parameter event for species " << model.species[p_prop].name;
		}
		break;
		
	case PAR_EVENT_BACKWARD_SQ_PROP:
		{
			ss << "INDIVIDUAL backward squash joint parameter event for species " << model.species[p_prop].name;
		}
		break;
		
	case IND_EVENT_TIME_PROP:
		{
			ss << "INDIVIDUAL event time sampler for species " << model.species[p_prop].name;
		}
		break;
		
	case IND_EVENT_RESAMPLE_PROP:
		{
			ss << "INDIVIDUAL event time sampler for species " << model.species[p_prop].name;
		}
		break;
		
	case IND_MULTI_EVENT_PROP:
		{
			ss << "INDIVIDUAL multi event time sampler for species " << model.species[p_prop].name;
		}
		break;
		
	case IND_EVENT_ALL_PROP:
		{
			ss << "INDIVIDUAL all event time sampler for species " << model.species[p_prop].name;
		}
		break;
		
	case IND_OBS_SWITCH_ENTER_SOURCE_PROP:
		ss << "INDIVIDUAL correct switch enter/source propsal for species " << model.species[p_prop].name;
		break;
		
	case IND_OBS_SWITCH_LEAVE_SINK_PROP:
		ss << "INDIVIDUAL correct switch leave/sink propsal for species " << model.species[p_prop].name;
		break;
	
	case CORRECT_OBS_TRANS_PROP:
		ss << "INDIVIDUAL correct obs trans propsal for species " << model.species[p_prop].name;
		break;
		
	case IND_LOCAL_PROP:
		{
			ss << "INDIVIDUAL local propsal for species " << model.species[p_prop].name 
					<< " classification " << model.species[p_prop].cla[cl_prop].name;
		}
		break;
		
	case IND_OBS_SAMP_PROP:
		{
			ss << "INDIVIDUAL sampler for species (observed) " << model.species[p_prop].name;
		}
		break;
		
	case IND_OBS_RESIM_PROP:
		{
			ss << "INDIVIDUAL resimulate for species (observed) " << model.species[p_prop].name;
		}
		break;
		
	case IND_OBS_RESIM_SINGLE_PROP:
		{
			ss << "INDIVIDUAL resimulate single cl for species (observed) " << model.species[p_prop].name;
		}
		break;
		
	case IND_UNOBS_RESIM_PROP:
		{
			ss << "INDIVIDUAL resimulate for species (unobserved) " << model.species[p_prop].name;
		}
		break;
	
	case IND_ADD_REM_PROP:
		{
			ss << "INDIVIDUAL add/remove (unobserved) " << model.species[p_prop].name;
		}
		break;
		
	case IND_ADD_REM_TT_PROP:
		{
			ss << "INDIVIDUAL add/remove with trans-tree (unobserved) " << model.species[p_prop].name;
		}
		break;
		
	case MBPII_PROP:
		{
			ss << "MBP TYPE II for species "  << model.species[p_prop].name;
		}
		break;
	
	case MBP_IC_POP_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "MBP for initial population for species "  << sp.name;
			ss << " for " << sp.cla[cl_prop].name << " compartment " << sp.cla[cl_prop].comp[c_prop].name;
		}
		break;
		
	case MBP_IC_POPTOTAL_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "MBP for total initial population for species "  << sp.name;
		}
		break;
		
	case MBP_IC_RESAMP_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "MBP resampling init_cond for "  << sp.name;
		}
		break;
		
	case DET_IC_POP_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "deterministic initial population for species "  << sp.name;
			ss << " for " << sp.cla[cl_prop].name << " compartment " << sp.cla[cl_prop].comp[c_prop].name;
		}
		break;
		
	case DET_IC_POPTOTAL_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "deterministic for total initial population for species "  << sp.name;
		}
		break;
		
	case DET_IC_RESAMP_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "deterministic resampling init_cond for "  << sp.name;
		}
		break;
		
		case INIT_COND_FRAC_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "Gibbs proposal for init_cond fractions "  << sp.name;
		}
		break;
	
	case IE_PROP:
		{
			ss << "IE sampler for " << model.species[p_prop].ind_effect[ie_prop].name;
		}
		break;
		
	case POP_ADD_REM_LOCAL_PROP:
		{
			ss << "LOCAL sampler add remove evnets for " << model.species[p_prop].name;
		}
		break;
		
	case POP_MOVE_LOCAL_PROP:
		{
			ss << "LOCAL sampler move events for " << model.species[p_prop].name;
		}
		break;
		
	case POP_IC_LOCAL_PROP:
		{
			ss << "LOCAL sampler init cond for " << model.species[p_prop].name;
		}
		break;
		
	case POP_END_LOCAL_PROP:
		{
			ss << "LOCAL sampler end for " << model.species[p_prop].name;
		}
		break;
		
	case POP_SINGLE_LOCAL_PROP:
		{
			ss << "LOCAL sampler single events for " << model.species[p_prop].name;
		}
		break;
		
	case POP_IC_PROP:
		{
			ss << "GLOBAL sampler init cond for " << model.species[p_prop].name;
		}
		break;
		
	case POP_IC_SWAP_PROP:
		{
			ss << "GLOBAL sampler init cond swap for " << model.species[p_prop].name;
		}
		break;
	}
	
	ss << " >>>>>>>" << endl;

	if(1 == 0) cout << "Affect like output is turned off in code" << endl;		
	else{
		auto imax = affect_like.size(); 
		//if(imax > 5) imax  = 5; 
		for(auto i = 0u; i < imax; i++){
			const auto &al = affect_like[i];
			ss << output.print_affect_like(al);
			
			if(true){
				auto num = 1u;
				while(i+1 < imax && al.type == affect_like[i+1].type && equal_vec(al.list,affect_like[i+1].list)){
					num++;
					i++;
				};  
				if(num > 1) ss << "*" << num;
			}
			ss << endl;
		}
		if(imax < affect_like.size()) ss << "...+ more" << endl;
	}
	
	if(false) ss << "Precalc output turned off in code" << endl;
	else{
		ss << "<<Precalc dependent>>" << endl;
		for(auto k = 0u; k < dependent.size(); k++){
			ss << model.str_spec_precalc(model.param_vec_name(dependent[k]),dependent_spec_precalc[k]);
		}
		ss << model.str_spec_precalc("Update after",spec_precalc_after);
		ss << model.str_spec_precalc("Update tv after",spec_precalc_tv_after);
	}
	
	if(!on) ss << "Proposal switched off" << endl;
	
	ss << endl;
	ss << endl;
	
	return ss.str();
}


/// Performs a Metropolis-Hastings proposal update 
void Proposal::MH(State &state)
{	
	auto pl = false;

	if(pl) state.check("mh before");
	
	auto &param_val = state.param_val;

	ntr++; 

	auto ps_fac = param_resample(param_val,state);
	if(ps_fac == UNSET){ update_si(REJECT); return;}
	
	if(pl){     
		cout << endl << endl;
		for(auto i : param_val.value_ch){
			cout << model.param_vec_name(i) << " " << param_val.value_old[i] << " -> " << param_val.value[i] << endl;
		}
		//for(auto val : param_val.precalc){
			//cout << val << ",";
		//}
		cout << "val" << endl;
	}
	
	auto like_ch = state.update_param(affect_like);
	
	auto al = calculate_al(like_ch,ps_fac);

	if(pl) print_like(like_ch);

	if(pl) cout << al << "al" << endl;
	
	if(ran() < al){ 
		if(pl) cout << "accept" << endl;
		nac++;
		state.accept(like_ch);
		update_si(ACCEPT);
	}
	else{ 
		if(pl) cout << "reject" << endl;
		state.restore(affect_like);
		update_si(REJECT); if(si > 3) si *= 0.75;
	}
	
	if(pl) state.check("mh after");
}

 
/// Finds the likelihood for iterative procedure
double Proposal::Li_iterative(ParamDirectSampleType type, double val, double q1, double q2, double ratio, double num_trans, unsigned int pri, const vector <double> &precalc) const 
{
	auto Li = 0.0;
	
	if(pri != UNSET) Li += prior_probability(val,model.prior[pri],precalc,model.eqn);
	
	switch(type){
	case MARKOV_RATE_DS: case EXP_RATE_NM_DS: case MARKOV_POP_RATE_DS:
		Li += num_trans*log(val) - q1*val;
		break;
		
	case MARKOV_MEAN_DS: case EXP_MEAN_NM_DS: case MARKOV_POP_MEAN_DS:
		Li += num_trans*log(1.0/val) - q1/val;
		break;
		
	case GAMMA_MEAN_DS: case ERLANG_MEAN_DS:
		Li += q2*log(1.0/val) - q1/val;
		break;
		
	case GAMMA_CV_DS:
		{
			val *= ratio;
			auto shape = 1/(val*val);
			Li += (shape-1)*q1 + shape*q2 + shape*log(shape)*num_trans - lgamma(shape)*num_trans;
		}
		break;
	
	case LOG_NORMAL_MEAN_DS:
		{
			Li += -(1.0/(2*q2))*(-2*(q1+num_trans*q2/2)*log(val)+num_trans*log(val)*log(val));
		}
		break;
	
	case LOG_NORMAL_CV_DS:
		{
			val *= ratio;
			auto va = log(1+val*val);  
			Li += -0.5*num_trans*log(va) - 0.5*(q2 +0.5*q1*va + 0.25*num_trans*va*va)/va;
		}
		break;
		
	case WEIBULL_SCALE_DS:
		Li += -num_trans*q2*log(val) - q1/pow(val,q2);
		break;
		
	default: emsg("Problem");
	}
	
	return Li;
}

	
/// Performs a direct sampling of a model parameter
void Proposal::direct_sample(State &state)
{	
	auto pl = false;

	if(pl) state.check("direct sample before");
	
	if(param_list.size() != 1) emsg("Should be only one parameter");

	auto th = param_list[0];
	
	const auto &pv = model.param_vec[th];
	
	auto pri = UNSET;
	if(pv.variety == PRIOR_PARAM) pri = pv.prior_ref;
	
	const auto &dsi = model.direct_sample[pv.direct_sample_ref];
	
	auto T = model.details.T;
	auto dt = model.details.dt;
	
	auto type = dsi.type;

	const auto &sp = model.species[dsi.p];
	const auto &ssp = state.species[dsi.p];
	
	auto value = state.param_val.value[th];
	
	const auto &precalc = state.param_val.precalc;
	
	double shape = UNSET, second_param = UNSET, var = UNSET;
	
	auto spe = dsi.second_param_eqn;

	auto num_trans = 0.0;                           // Total number of transitions
	
	auto q1 = 0.0, q2 = 0.0;                    // Used to keep trck of sums
	
	if(spe != UNSET){
		second_param = model.eqn[spe].calculate_param(precalc);
		
		switch(type){
		case GAMMA_MEAN_DS: case GAMMA_CV_DS: 
			shape = 1.0/(second_param*second_param);
			break;
		
		case ERLANG_MEAN_DS: case WEIBULL_SCALE_DS:
			shape = second_param;
			break;
	
		case LOG_NORMAL_MEAN_DS: case LOG_NORMAL_CV_DS:
			var = log(1+second_param*second_param);
			break;
			
		default: break;
		}
	}
	
	for(auto m : dsi.list){
		switch(type){
		case MARKOV_RATE_DS: case MARKOV_MEAN_DS:
			{
				auto &me_vari = ssp.markov_eqn_vari[m];

				auto &mvdiv = me_vari.div;
				auto &val_t = me_vari.value_t;
				
				for(auto ti = 0u; ti < mvdiv.size(); ti++){	
					auto &div = mvdiv[ti];
					
					auto val = val_t[ti];
					if(val < 0) val = 0;
					
					q1 += val*div.indfac_int;
					num_trans += div.ind_trans.size();
				}
			}
			break;
		
		case MARKOV_POP_RATE_DS: case MARKOV_POP_MEAN_DS:
			{
				auto tr = m;
				const auto &tn = ssp.trans_num[tr];
				const auto &tnm = ssp.tnum_mean_st[tr];
		
				for(auto ti = 0u; ti < T; ti++){
					auto i = tn[ti];
					if(i < 0){ nfa++; return;}
					q1 += tnm[ti];
					num_trans += i;
				}
			}
			break;
			
		default:
			{		
				const auto &nmt = sp.nm_trans[m];
			
				const auto &eq = model.eqn[nmt.dist_param_eq_ref[0]];

				NmUpdate update = UPDATE_NO_TIME;
				if(eq.time_vari == true) update = UPDATE_TIME;
				if(eq.ind_eff == true) update = UPDATE_IND;
			
				double first_param = UNSET; 
				if(update == UPDATE_NO_TIME) first_param = eq.calculate_param(precalc);
				
				auto &nm_ref = ssp.nm_trans_ev_ref[m];
				
				for(auto ti = 0u; ti < T; ti++){	
					auto &nmt_er = nm_ref[ti];
				
					if(nmt_er.size() > 0){	
						const auto &popcomb = state.popcomb_t[ti];
							
						if(update == UPDATE_TIME) first_param = eq.calculate(ti,popcomb,precalc);
					
						for(auto &nmti : nmt_er){
							auto &ind = ssp.individual[nmti.i];

							if(update == UPDATE_IND) first_param = eq.calculate_indfac(ind,ti,popcomb,precalc);
						
							auto &ev = ind.ev;
						
							auto e_end = nmti.e_end;
						
							auto &ev_end = ev[e_end];
							auto e_begin = ev_end.e_origin;
							if(e_begin == UNSET) emsg("Should not be unset");
						
							auto t_trans = ev_end.tdiv;
							auto t_from = ev[e_begin].tdiv;
						
							auto dtdiv = t_trans - t_from;
							if(dtdiv <= 0) emsg("zero time4");

							num_trans++;
							
							switch(type){	
							case EXP_RATE_NM_DS:
								{
									auto c = dt*first_param/value;
									q1 += c*dtdiv;
								}
								break;
							
							case EXP_MEAN_NM_DS:
								{
									auto c = dt*value/first_param;
									q1 += c*dtdiv;
								}
								break;
								
							case GAMMA_MEAN_DS: case ERLANG_MEAN_DS:
								{
									auto c = value*dt*shape/first_param;
									q1 += c*dtdiv;
									q2 += shape;
								}
								break;
							
							case GAMMA_CV_DS:
								{
									auto mean = first_param/dt;
									q1 += log(dtdiv);
									q2 += -dtdiv/mean-log(mean);
								}
								break;
							
							case LOG_NORMAL_MEAN_DS:
								{
									q1 += log(dtdiv*dt*value/first_param);
								}
								break;
								
							case LOG_NORMAL_CV_DS:
								{
									auto d = log(dtdiv*dt/first_param);
									q1 += d;
									q2 += d*d;
								}
								break;

							case WEIBULL_SCALE_DS:
								{
									q1 += pow(dtdiv*dt*value/first_param,shape); 
									q2 = shape;
								}
								break;
							
							default: emsg("prob DS"); break;
							}	
						}
					}
				}
			}
		}
		break;
	}

	ntr++; 

	string warn;
	auto probif = 0.0, probfi = 0.0;
	double value_new = UNSET;

	if(num_trans == 0){ nfa++; return;}
	
	auto iterative = false;
	
	auto iter_prob = DIRECT_ITER_PROB;
	
	switch(type){
	case MARKOV_RATE_DS: case MARKOV_POP_RATE_DS:
		if(ran() < iter_prob) iterative = true;
		else{
			auto alpha = num_trans+1;
		
			auto beta = q1/value;
			auto mean = alpha/beta;
				
			auto cv = 1/sqrt(alpha);

			probfi = gamma_normal_probability(value,mean,cv);
			value_new = gamma_normal_sample(mean,cv,warn);
			probif = gamma_normal_probability(value_new,mean,cv);
		}
		break;	
	
	case MARKOV_MEAN_DS: case MARKOV_POP_MEAN_DS:
		if(ran() < iter_prob) iterative = true;
		else{
			auto alpha = num_trans-1;
			auto beta = q1*value;
			
			probfi = inv_gamma_probability(value,alpha,beta);
			value_new = inv_gamma_sample(alpha,beta);
			probif = inv_gamma_probability(value_new,alpha,beta);
		}
		break;	
		
	case EXP_RATE_NM_DS:
		if(ran() < iter_prob) iterative = true;
		else{
			auto alpha = num_trans+1;
			if(alpha < 1){ nfa++; return;}
			auto beta = q1;
	
			auto cv = 1.0/sqrt(alpha);
			auto mean = alpha/beta;
			
			probfi = gamma_normal_probability(value,mean,cv);
			value_new = gamma_normal_sample(mean,cv,warn);
			probif = gamma_normal_probability(value_new,mean,cv);
		}
		break;		
		
	case EXP_MEAN_NM_DS:
		if(ran() < iter_prob) iterative = true;
		else{
			auto alpha = num_trans-1;
			if(alpha < 2){ nfa++; return;}
	
			probfi = inv_gamma_probability(value,alpha,q1);
			value_new = inv_gamma_sample(alpha,q1);
			probif = inv_gamma_probability(value_new,alpha,q1);
		}
		break;		
						
	case GAMMA_MEAN_DS:	case ERLANG_MEAN_DS:
		if(ran() < iter_prob) iterative = true;
		else{
			auto alpha = q2-1;
			if(alpha < 2){ nfa++; return;}
	
			probfi = inv_gamma_probability(value,alpha,q1);
			value_new = inv_gamma_sample(alpha,q1);
			probif = inv_gamma_probability(value_new,alpha,q1);
		}
		break;
	
	case LOG_NORMAL_MEAN_DS:
		if(ran() < iter_prob) iterative = true;
		else{
			auto var_samp = var/num_trans;
			
			auto cv_samp = sqrt(exp(var_samp)-1);
		
			auto mean_samp = exp((q1/num_trans) + var/2 + var_samp/2);
			
			// This is only approximately log-normal distributed
			probfi = lognormal_normal_probability(value,mean_samp,cv_samp);
			value_new = lognormal_normal_sample(mean_samp,cv_samp,warn);
			probif = lognormal_normal_probability(value_new,mean_samp,cv_samp);
		}
		break;
	
	case GAMMA_CV_DS:	
	case LOG_NORMAL_CV_DS:
	case WEIBULL_SCALE_DS: 
		iterative = true; 
		break;
		
	default: emsg("res prob"); break;
	}
	
	if(iterative){  // Iterative sampling
		auto ratio = 1.0;
		
		switch(type){
		case MARKOV_RATE_DS: q1 /= value; break;
		case MARKOV_MEAN_DS: q1 *= value; break;
		case EXP_RATE_NM_DS: break;
		case EXP_MEAN_NM_DS: break;
		case GAMMA_MEAN_DS: break;
		case GAMMA_CV_DS: ratio = second_param/value; break;
		case ERLANG_MEAN_DS: break;
		case LOG_NORMAL_MEAN_DS: q2 = var; break;
		case LOG_NORMAL_CV_DS: ratio = second_param/value; break;
		case WEIBULL_SCALE_DS: break;
		case MARKOV_POP_RATE_DS: q1 /= value; break;
		case MARKOV_POP_MEAN_DS: q1 *= value; break;
		default: emsg("prob"); break;
		}
		
		auto val = value;
	
		const auto &precalc = state.param_val.precalc;

		auto L = Li_iterative(type,val,q1,q2,ratio,num_trans,pri,precalc);

		for(auto loop = 0u; loop < DIRECT_ITER_LOOP; loop++){
			auto val_p = val + normal_sample(0,si,warn);
			if(val_p > 0){
				auto L_p = Li_iterative(type,val_p,q1,q2,ratio,num_trans,pri,precalc);
				auto dL = L_p-L;
				auto al = exp(dL);
				if(ran() < al){
					if(dL < 0) probif += dL; else probfi += -dL;
					L = L_p;
					val = val_p;
					update_si(ACCEPT);
				}
				else{
					update_si(REJECT);
				}
			}
		}
			
		value_new = val;
	}
	

	if(warn != "" || probif == LI_WRONG || probfi == LI_WRONG){ nfa++; return;}
	
	auto &param_val = state.param_val;

	param_direct_update(value_new,param_val,state);
	
	if(pl){     
		cout << endl << endl;
		for(auto i : param_val.value_ch){
			cout << model.param_vec_name(i) << " " << param_val.value_old[i] << " -> " << param_val.value[i] << endl;
		}
		cout << "val" << endl;
	}
	
	auto like_ch = state.update_param(affect_like);
	
	auto al = calculate_al(like_ch,probfi-probif);
	
	if(pl) print_like(like_ch);
	if(pl) cout << al << "al" << endl;
	
	if(ran() < al){ 
		if(pl) cout << "accept" << endl;
		nac++;
		state.accept(like_ch);
	}
	else{ 
		if(pl) cout << "reject" << endl;
		state.restore(affect_like);
	}
	
	if(pl) state.check("direct sample after");
}


/// Performs a parameter change in a determinisitic model
void Proposal::param_det(State &state)
{	
	if(!model.deterministic) emsg("must be determinisitic");

	auto pl = false;
	
	InitCondValue init_cond_store;
	
	ntr++;
	
	auto ps_fac = 0.0;
	
	switch(type){
	case DET_PARAM_PROP: case DET_LOG_PARAM_PROP:
		{
			ps_fac = param_resample(state.param_val,state,true);
			if(ps_fac == UNSET){
				update_si(REJECT); 
				return;
			}

			if(pl){     
				cout << endl << endl;
				const auto &param_val = state.param_val;
				for(auto i : param_val.value_ch){
					cout << model.param_vec_name(i) << " " << param_val.value_old[i] << " -> " << param_val.value[i] << endl;
				}
			}
		}
		break;
	
	case DET_IC_POP_PROP: case DET_IC_POPTOTAL_PROP: case DET_IC_RESAMP_PROP:
		{
			auto &ssp = state.species[p_prop];
			
			init_cond_store = ssp.init_cond_val;

			auto res = propose_init_cond(ssp.init_cond_val,state);
			
			if(res != IC_SUCCESS){
				ssp.init_cond_val = init_cond_store;
				if(res != IC_ZERO){
					update_si(REJECT);
					if(type == DET_IC_POP_PROP || type == DET_IC_POPTOTAL_PROP){
						if(si < POP_SI_LIM) si = POP_SI_LIM;
					}
				}
				return;
			}
		}
		break;
	
	default: emsg("op err"); break;
	}

	auto like_st = state.like;
	
	state.determinisitic_resimulate();
	
	auto like_ch = state.get_like_ch(like_st);
	
	auto al = calculate_al(like_ch,ps_fac);
	if(pl){
		cout << " " << al << " al" << endl; 
	}
	
	if(ran() < al){
		if(pl) cout << "accept" << endl;	
		nac++;
		state.param_val.clear();
		state.popcomb_store.clear();
		update_si(ACCEPT50); 
		if(si > 1 && type == DET_IC_RESAMP_PROP) si = 1;
	}
	else{ 
		if(pl) cout << "reject" << endl;
		
		switch(type){
		case DET_IC_POP_PROP: case DET_IC_POPTOTAL_PROP: case DET_IC_RESAMP_PROP:
			state.species[p_prop].init_cond_val = init_cond_store;
			break;
		default: break;
		}
		
		state.param_val.restore();
		
		state.like = like_st;
		
		update_si(REJECT);

		if(type == DET_IC_POP_PROP || type == DET_IC_POPTOTAL_PROP){
			if(si < POP_SI_LIM) si = POP_SI_LIM;
		}
	}
}


/// Performs a MBP proposal update
void Proposal::mbp(State &state)
{
	auto pl = false;
	
	if(pl) state.check_precalc_dif("BEFORE");
	
	InitCondValue init_cond_store;
	
	auto &ssp = state.species[p_prop];
	
	ntr++;
	
	auto popnum_t_st = state.popnum_t;
	auto popcomb_t_st = state.popcomb_t;
	
	vector <PopcombWStore> popcombw_store;
	state.popcomb_store.clear();
	
	auto sim_prob = 0.0;
	auto ps_fac = 0.0;
	
	switch(type){
	case MBP_PROP: case LOG_MBP_PROP: case MBP_BERNOULLI_PROP:
		{
			ps_fac = param_resample(state.param_val,state,true);
			if(ps_fac == UNSET){
				update_si(REJECT); 
				return;
			}

			if(pl){     
				cout << endl << endl;
				const auto &param_val = state.param_val;
				for(auto i : param_val.value_ch){
					cout << model.param_vec_name(i) << " " << param_val.value_old[i] << " -> " << param_val.value[i] << endl;
				}
			}
		}
		break;
		
	case MBPII_PROP:
		sim_prob = si; 
		break;
		
	case MBP_IC_POP_PROP: case MBP_IC_POPTOTAL_PROP: case MBP_IC_RESAMP_PROP:
		{
			init_cond_store = ssp.init_cond_val;

			auto res = propose_init_cond(ssp.init_cond_val,state);
			
			if(res != IC_SUCCESS){
				ssp.init_cond_val = init_cond_store;
				if(res != IC_ZERO){
					update_si(REJECT);
					if(type == MBP_IC_POP_PROP || type == MBP_IC_POPTOTAL_PROP){
						if(si < POP_SI_LIM) si = POP_SI_LIM;
					}
				}
				return;
			}
			
			state.update_pop_t_init(p_prop,init_cond_store.cnum,ssp.init_cond_val.cnum);
		}
		break;
		
	default: emsg("op err"); break;
	}
	
	state.mbp_update_initial_state(pop_change_info.popcombw_affect,popcombw_store);
	
	if(ssp.type != POPULATION) emsg("must be population");
	
	auto trans_num_st = ssp.trans_num;
	auto tnum_mean_st_st = ssp.tnum_mean_st;
	auto cpop_st_st = ssp.cpop_st;
	auto markov_eqn_vari_st = ssp.store_markov_eqn_vari();
	
	//state.timer[TEMP2] -= clock();
	ssp.mbp(sim_prob,state.popnum_t,state.popcomb_t,state.popcombw_value);
	//state.timer[TEMP2] += clock();

	//state.timer[TEMP3] -= clock();
	auto like_ch = state.update_param(affect_like);
	//state.timer[TEMP3] += clock();
	
	auto al = calculate_al(like_ch,ps_fac);
	if(pl) cout << al << " al" << endl; 

	if(ran() < al){
		if(pl) cout << "accept" << endl;
		nac++;
		
		switch(type){
		case MBP_IC_POP_PROP: case MBP_IC_POPTOTAL_PROP: case MBP_IC_RESAMP_PROP:
			ssp.likelihood_init_cond(like_ch.init_cond);
			break;
		default: break;
		}
		
		state.accept(like_ch);
		ssp.mbp_accept(state.like.markov);
		update_si(ACCEPT50); 
		if(si > 1 && (type == MBPII_PROP || type == MBP_IC_RESAMP_PROP)) si = 1;
	}
	else{ 
		if(pl) cout << "reject" << endl;
		for(const auto &pcw : popcombw_store) state.popcombw_value[pcw.i] = pcw.value;
		state.popnum_t = popnum_t_st;
		state.popcomb_t = popcomb_t_st;
		ssp.trans_num = trans_num_st;
		ssp.tnum_mean_st = tnum_mean_st_st;
		ssp.cpop_st = cpop_st_st;
		ssp.restore_markov_eqn_vari(markov_eqn_vari_st);
	
		switch(type){
		case MBP_IC_POP_PROP: case MBP_IC_POPTOTAL_PROP: case MBP_IC_RESAMP_PROP:
			ssp.init_cond_val = init_cond_store;
			break;
		default: break;
		}
		
		state.restore(affect_like);		
		update_si(REJECT);

		if(type == MBP_IC_POP_PROP || type == MBP_IC_POPTOTAL_PROP){
			if(si < POP_SI_LIM) si = POP_SI_LIM;
		}
	}
	
	if(pl) state.check_precalc_dif("AFTER");
	
	if(pl) state.check("mbp");
	
	//state.timer[TEMP1] += clock();
}


/// Performs a Metropolis-Hastings proposal update for an individual event time
void Proposal::MH_event(State &state)
{
	auto pl = false;

	auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	
	double t_start = 0, t_end = model.details.T;

	for(auto i = 0u; i < ssp.individual.size(); i++){	
		if(i >= sp.nindividual_obs || sp.individual[i].move_needed){
			auto &ind = ssp.individual[i];
		
			auto loop_max = ind.ev.size();
		
			for(auto loop = 0u; loop < loop_max; loop++){
				auto &event = ind.ev;
			
				auto e = (unsigned int)(ran()*event.size());
				if(e == event.size()) emsg("event not in range");
				auto &ev = event[e];
				
				if(ev.observed == false){
					switch(ev.type){
					case NM_TRANS_EV: case M_TRANS_EV:
						if(!(sp.period_exist && ev.c_after != UNSET && sp.comp_period[ev.c_after][ev.cl])){							
							auto t = ev.tdiv;
					
							auto tmin = t_start, tmax = t_end;
							get_tminmax(tmin,tmax,e,event,sp);
							
							auto tr_gl = ev.tr_gl;
							auto &samp = ind_sampler[tr_gl];
							
							string warn;
							auto dt = normal_sample(0,samp.si,warn);
							if(dt == UNSET) emsg("Problem with MCMC proposal2: "+warn);
							
							auto t_new = t + dt;
							
							samp.ntr++;
							if(t_new <= tmin || t_new >= tmax){
								samp.nfa++;
								update_ind_samp_si(tr_gl,REJECT,samp.ntr);
							}
							else{
								auto ev_new = ind.ev;
									
								auto tr_gl_new = ssp.move_event(ev_new,e,t_new);
		
								if(pl){
									cout << endl << endl;
									cout << t << " -> " << t_new << " time change" << endl;
									cout << ind.name << endl;
									cout << "event old:" << endl; ssp.print_event(ind.ev);
									cout << "event new:" << endl; ssp.print_event(ev_new);
								}
							
								auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
								
								if(!uii.success){
									samp.nfa++;
									update_ind_samp_si(tr_gl,REJECT,samp.ntr);
								}
								else{
									auto dprob = 0.0;
									if(tr_gl_new != UNSET){  // Accounts for differeces in time sampler
										const auto &samp_new = ind_sampler[tr_gl_new];
										auto dt = t_new-t;
										dprob = normal_probability(dt,0,samp_new.si) - normal_probability(dt,0,samp.si); 
									}
									
									auto al = calculate_al(uii.like_ch,uii.dprob+dprob);
							
									if(pl) cout << i << " " <<  al << " " << e << " al" << endl;
								
									if(ran() < al){
										if(pl) cout << " accept" << endl;
										samp.nac++;
										state.accept_update_ind(uii);
										update_ind_samp_si(tr_gl,ACCEPT50,samp.ntr);
									}
									else{ 
										if(pl) cout << "reject" << endl;
										state.restore_back();
										update_ind_samp_si(tr_gl,REJECT,samp.ntr);
									}
									
									if(pl) state.check("ind prop event");
									if(pl) state.check_pop_t("Pnum");
								}
							}
						}
						break;
						
					default: break;
					}
				}
			}
		}
	}
	
	if(pl) cout << " done" << endl;
}


/// Performs a resampling of event time
void Proposal::MH_resample_event(State &state)
{
	auto pl = false;
	
	auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	
	auto trans_norm_dist = ssp.get_trans_norm_dist();
	
	double t_start = 0, t_end = model.details.T;

	for(auto i = 0u; i < ssp.individual.size(); i++){	
		if(i >= sp.nindividual_obs || sp.individual[i].move_needed){
			auto &ind = ssp.individual[i];
		
			auto loop_max = ind.ev.size();
		
			for(auto loop = 0u; loop < loop_max; loop++){
				auto &event = ind.ev;
			
				auto e = (unsigned int)(ran()*event.size());
				if(e == event.size()) emsg("event not in range");
				auto &ev = event[e];
				
				if(ev.observed == false){
					switch(ev.type){
					case NM_TRANS_EV: case M_TRANS_EV:
						if(!(sp.period_exist && ev.c_after != UNSET && sp.comp_period[ev.c_after][ev.cl])){							
							auto t = ev.tdiv;
					
							auto tmin = t_start, tmax = t_end;
							get_tminmax(tmin,tmax,e,event,sp);
	
							auto trg = ev.tr_gl;					
							
							unsigned int trg_af;
							{
								auto e_after = get_event_after(e,event);
								if(e_after == UNSET) trg_af = UNSET;
								else trg_af = event[e_after].tr_gl;
							}
							
							auto tnd = ssp.event_trans_norm_dist(trg,trg_af,tmin,tmax,ind,trans_norm_dist);
										
							auto &samp = ind_sampler[trg];
							
							samp.ntr++;
							if(!tnd.on){
								samp.nfa++;
							}
							else{
								string warn;
								
								auto t_new = ssp.sample_trans_norm_dist(tnd,tmin,tmax,warn);
								
								auto probif = ssp.prob_trans_norm_dist(t_new,tnd,tmin,tmax);
						
								if(t_new <= tmin || t_new >= tmax){
									samp.nfa++;
								}
								else{
									auto ev_new = ind.ev;
										
									auto tr_gl_new = ssp.move_event(ev_new,e,t_new);
			
									if(pl){
										cout << endl << endl;
										cout << t << " -> " << t_new << " time change" << endl;
										cout << ind.name << endl;
										cout << "event old:" << endl; ssp.print_event(ind.ev);
										cout << "event new:" << endl; ssp.print_event(ev_new);
									}
								
									auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
									
									if(!uii.success){
										samp.nfa++;
									}
									else{
										double probfi;
										if(tr_gl_new == UNSET){
											probfi = ssp.prob_trans_norm_dist(t,tnd,tmin,tmax);
										}
										else{
											auto tnd_new = ssp.event_trans_norm_dist(tr_gl_new,trg_af,tmin,tmax,ind,trans_norm_dist);
											probfi = ssp.prob_trans_norm_dist(t,tnd_new,tmin,tmax);
										}
										
										auto al = calculate_al(uii.like_ch,uii.dprob+probfi-probif);
								
										if(pl) cout << i << " " <<  al << " " << e << " al" << endl;
									
										if(ran() < al){
											if(pl) cout << " accept" << endl;
											samp.nac++;
											state.accept_update_ind(uii);
										}
										else{ 
											if(pl) cout << "reject" << endl;
											state.restore_back();
										}
										
										if(pl) state.check("ind prop event");
										if(pl) state.check_pop_t("Pnum");
									}
								}
							}
						}
						break;
						
					default: break;
					}
				}
			}
		}
	}
	
	if(pl) cout << " done" << endl;
}


/// Performs a Metropolis-Hastings proposal update for multiple individual event times
void Proposal::MH_multi_event(State &state)
{
	//if(skip_proposal(0.5)) return;

	auto pl = false;

	auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	
	for(auto i = 0u; i < ssp.individual.size(); i++){	
		if(i >= sp.nindividual_obs || sp.individual[i].move_needed){
			auto &ind = ssp.individual[i];
		
			auto loop_max = ind.ev.size();
			for(auto loop = 0u; loop < loop_max; loop++){
				auto &event = ind.ev;
				auto E = event.size();
			
				// Samples to root event
				auto e = (unsigned int)(ran()*E);
				if(e == E) emsg("event not in range");
				
				auto lm = ssp.get_ev_link_listmove(e,event,ind,state.popcomb_t);
				if(lm.list.size() > 1){
					auto trange = ssp.ev_link_trange(lm,event);
					
					auto tr_gl = event[lm.list[0]].tr_gl;
				
					auto &samp = ind_sampler[tr_gl];
					
					vector <EventMove> evmo;
					
					auto ill = false;
					
					string warn;
					auto dt = normal_sample(0,samp.si,warn);
					if(dt == UNSET) emsg("Problem with MCMC proposal3: "+warn);
					
					if(dt >= trange.tdivmax || dt < trange.tdivmin) ill = true;
					else{
						// Reorders events 
						for(auto e = 0u; e < E; e++){
							auto tnew = event[e].tdiv;
							if(lm.move[e]){
								tnew += dt;
							}
							
							EventMove em;
							em.tdiv = tnew;
							em.e = e;
							em.move = lm.move[e];
							evmo.push_back(em);
						}
					}
					
					vector <Event> ev_new;
					unsigned int tr_gl_new;
					if(!ill){
						vector <bool> move_new;
						for(auto e = 0u; e < E; e++){
							const auto &evm = evmo[e];
							auto ev = event[evm.e];
							ev.tdiv = evm.tdiv;
							ev_new.push_back(ev);
							move_new.push_back(evm.move);
						}
					
						ssp.ensure_consistent(ev_new);
					
						if(pl){
							cout << endl << endl;
							cout << ind.name << endl;
							cout << "event old:" << endl; ssp.print_event(ind.ev);
							cout << "event new:" << endl; ssp.print_event(ev_new);
						}
						
						auto e_new = 0u; while(e_new < E && move_new[e_new] == false) e_new++;
						if(e_new == E) emsg("Should not be E");
						
						auto lm_new = ssp.get_ev_link_listmove(e_new,ev_new,ind,state.popcomb_t);
						
						if(lm.list.size() != lm_new.list.size())  ill = true;
						else{
							if(!equal_vec(lm_new.move,move_new)) ill = true;
							else{
								tr_gl_new = event[lm_new.list[0]].tr_gl;
							}
						}
					}
					
					samp.ntr++;
					if(ill){
						samp.nfa++;
						update_ind_samp_si(tr_gl,REJECT,samp.ntr);
					}
					else{		
						auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
								
						if(!uii.success){
							samp.nfa++;
							update_ind_samp_si(tr_gl,REJECT,samp.ntr);
						}
						else{
							auto dprob = 0.0;
							if(tr_gl_new != tr_gl){  // Accounts for differeces in time sampler
								const auto &samp_new = ind_sampler[tr_gl_new];
								dprob = normal_probability(dt,0,samp_new.si) - normal_probability(dt,0,samp.si); 
							}
							
							auto al = calculate_al(uii.like_ch,uii.dprob+dprob);
					
							if(pl) cout << i << " " <<  al << " " << e << " al" << endl;
						
							if(ran() < al){
								if(pl) cout << " accept" << endl;
								samp.nac++;
								state.accept_update_ind(uii);
								update_ind_samp_si(tr_gl,ACCEPT50,samp.ntr);
							}
							else{ 
								if(pl) cout << "reject" << endl;
								state.restore_back();
								update_ind_samp_si(tr_gl,REJECT,samp.ntr);
							}

							if(pl) state.check("ind multi event");
						}
					}
				}
			}
		}
	}
	if(pl) cout << " done" << endl;
}
	

/// Performs a Metropolis-Hastings proposal update for all individual event times
void Proposal::MH_event_all(State &state)
{
	//if(skip_proposal(0.5)) return;

	auto pl = false;

	auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	
	double t_start = 0, t_end = model.details.T;

	for(auto i = 0u; i < sp.nindividual_obs; i++){	
		if(sp.individual[i].move_needed){
			auto &ind = ssp.individual[i];
		
			auto &event = ind.ev;
			auto E = event.size();
			
			auto emin = 0u; auto emax = E;
			
			auto tmin = t_start;
			auto tmax = t_end;
			
			if(event[0].type == ENTER_EV){ emin = 1; tmin = event[0].tdiv;}
			if(event[E-1].type == LEAVE_EV){ emax = E-1; tmax = event[E-1].tdiv;}
			
			auto ill = false;
			if(emin == emax) ill = true;
			else{	
				for(auto e = emin; e < emax; e++){
					if(event[e].observed) ill = true;
				}
			}
			
			if(ill == false){
				auto &samp = ind_sampler[i];
				
				string warn;
				auto dt = normal_sample(0,samp.si,warn);
				if(dt == UNSET) emsg("Problem with MCMC proposal4: "+warn);
				
				if(dt > 0){
					if(event[emax-1].tdiv+dt > tmax) ill = true;
				}
				else{
					if(emin < E && event[emin].tdiv+dt < tmin) ill = true;
				}
			
				samp.ntr++;
				if(ill){
					samp.nfa++;
					update_ind_samp_si(i,REJECT,samp.ntr);
				}
				else{
					auto ev_new = event;
					for(auto e = emin; e < emax; e++){
						ev_new[e].tdiv += dt;
					}
					
					if(pl){
						cout << endl << endl;
						cout << ind.name << endl;
						cout << "event old:" << endl; ssp.print_event(ind.ev);
						cout << "event new:" << endl; ssp.print_event(ev_new);
					}
					
					auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
								
					if(!uii.success){
						samp.nfa++;
						update_ind_samp_si(i,REJECT,samp.ntr);
					}
					else{	
						auto al = calculate_al(uii.like_ch,uii.dprob);
				
						if(pl) cout << i << " " <<  al << " al" << endl;
					
						if(ran() < al){
							if(pl) cout << " accept" << endl;
							samp.nac++;
							state.accept_update_ind(uii);
							update_ind_samp_si(i,ACCEPT50,samp.ntr);
						}
						else{ 
							if(pl) cout << "reject" << endl;
							state.restore_back();
							update_ind_samp_si(i,REJECT,samp.ntr);
						}

						if(pl) state.check("ind event all prop");

						if(pl){
							state.check_pop_t("Pnum");
						}
					}
				}
			}
		}
	}
	if(pl) cout << " done" << endl;
}


/// Performs Metropolis-Hastings local updates for observed individuals in system
void Proposal::MH_ind_local(State &state)
{
	auto pl = false;     
			
	auto &sp = model.species[p_prop];
	auto N = sp.nindividual_in;

	auto cl = cl_prop;
		
	auto &ssp = state.species[p_prop];
		
	vector <LocalIndChange> licha;
	
	vector < vector <unsigned int> > lc_ref;
	lc_ref.resize(N);

	// Adds all possible local changes
	for(auto i = 0u; i < N; i++){
		auto add = ssp.local_ind_change(i,cl);
		add_li_cha(i,add,licha,lc_ref);
	}
	
	if(false){
		for(auto &lich : licha) ssp.print_local_ind_change(lich);
		emsg("local changes");	
	}
		
	const vector <Event> empty_event;           

	if(licha.size() > 0){
		auto loopmax = (unsigned int)(licha.size());
		if(loopmax > N) loopmax = N;
		if(loopmax == 0) loopmax = 1;

		Event enew;
		enew.move_c = UNSET;
		enew.cl = cl;
		enew.observed = false;
		enew.inf_node_ref = UNSET;
		enew.ind_inf_from = IndInfFrom();	

		auto nind_obs = sp.nindividual_obs;
	
		for(auto loop = 0u; loop < loopmax; loop++){
			auto index = (unsigned int)(ran()*licha.size());

			if(pl) cout << endl << endl << "START" << endl;
			
			const auto &lich = licha[index];
			
			vector <Event> ev_new;
			
			if(pl){
				ssp.print_local_ind_change(lich);
				cout << "event older:" << endl; ssp.print_event(ssp.individual[lich.i].ev);
			}
			//cout << "event older:" << endl; ssp.print_event(ssp.individual[lich.i].ev);
			//ssp.print_local_ind_change(lich);
		
			auto timefac = 1.0;
		
			auto prob_try = ssp.create_local_change(timefac,lich,ev_new,enew,nind_obs,empty_event,LOCAL_FORWARD);
		
			//prob_try = 1.0/timefac;
			//prob_try = 1;
			
			auto &si = swap_info[lich.swap_rep_ref];
			si.ntr++;
		
			if(prob_try == 0){
				si.nzero++;
			}
			else{
				if(ran() > prob_try){
					si.nfilt++;
				}
				else{
					si.ntr2++;
					
					auto ev_store = ssp.individual[lich.i].ev;
					if(pl){
						cout << endl << endl << "Local change:" << endl;
						ssp.print_local_ind_change(lich);
				
						cout << "event old:" << endl; ssp.print_event(ssp.individual[lich.i].ev);
						cout << "event new:" << endl; ssp.print_event(ev_new);
					}
				
					auto i = lich.i;
				
					auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
								
					if(!uii.success){
						si.nfa++;
					}
					else{
						auto add = ssp.local_ind_change(i,cl);
					
						auto al = calculate_al(uii.like_ch,uii.dprob);
						
						// Accounts for change in number of potential proposals
						auto Ni = licha.size();
						auto Nf = Ni + add.size() - lc_ref[i].size();
						if(Nf != Ni) al *= double(Ni)/Nf; 
										
						al *= timefac/prob_try;
					
						//if(al < 0.95) emsg("UU");
						if(pl) cout << al << " al" << endl;
						
						if(ran() < al){ 
							if(pl) cout << "accept" << endl;
						
							//if(testing) ssp.swap_check_rev_prob_try(prob_try,timefac,lich,add,ev_store);
							
							si.nac++;
							remove_li_cha(i,licha,lc_ref);
							add_li_cha(i,add,licha,lc_ref);
							state.accept_update_ind(uii);	
							if(testing){ if(Nf != licha.size()) emsg("Wrong number");}
						}
						else{
							if(pl) cout << "reject" << endl;
							state.restore_back();
						}
						
						if(pl) state.check("ind local prop");
					}
				}		
			}
		}		
	}

	//emsg("RR");

	if(false){  // Used for testing
		for(auto j = 0u; j < licha.size(); j++){
			const auto &lic = licha[j];
			if(lc_ref[lic.i][lic.ref] != j) emsg("Problem with reference"); 
		}
		
		for(auto i = 0u; i < N; i++){
			for(auto j : lc_ref[i]){
				if(licha[j].i != i) emsg("Problem with reference i");
			}
		}
		
		auto lc_ref_st = lc_ref;
		auto licha_st = licha;
	
		for(auto i = 0u; i < N; i++) lc_ref[i].clear();
		licha.clear();
		
		for(auto i = 0u; i < N; i++){	
			auto add = ssp.local_ind_change(i,cl);
			add_li_cha(i,add,licha,lc_ref);
		}
		
		if(licha.size() != licha_st.size()) emsg("licha prob");
		for(auto i = 0u; i < N; i++){
			if(lc_ref[i].size() != lc_ref_st[i].size()) emsg("lc_ref problem");
		}
		
		state.check("  ind prop");
	}
}


/// Performs a sampling proposal update for an observed individual 
void Proposal::sample_ind_obs(State &state)
{
	auto pl = false;
	
	auto burn = burn_info.on;

	if(pl) state.check("before");
	
	const auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	
	IndEvSampler ind_ev_samp(ssp.markov_eqn_vari,ssp.individual,model.details,sp,ssp.obs_eqn_value,ssp.obs_trans_eqn_value,model.eqn,state.genetic_value.inf_node,state.param_val.precalc,state.popcomb_t);
	
	ind_ev_samp.setup_nm();
	
	for(auto i = 0u; i < sp.nindividual_in; i++){
		//for(auto i = 1u; i <2; i++){
		auto &ind = ssp.individual[i];
		
		if(sp.individual[i].simulation_needed){
			for(auto cl = 0u; cl < sp.ncla; cl++){
				if(sp.individual[i].sample_needed[cl] || ssp.all_events_correct(i,cl) == false){
					if(pl) cout << endl << endl << i << "update    cl=" << cl << endl;
			
					if(ind_ev_samp.needed(i,cl) == true){
						auto &isp = ind_sim_prob_cl[i][cl];
					
						if(ran() < isp.prob){
							ntr++; if(burn) isp.ntr++;
							
							ind_ev_samp.generate_ind_obs_timeline();
							//ind_ev_samp.print_ind_obs_timeline();
							
							auto probif = 0.0;
						
							auto ev_new = ind_ev_samp.sample_events(probif);
							
							if(pl){	
								cout << i << " " << ind.name << "  individual" << endl;
								cout << "old: "; ssp.print_event(ind.ev);
								cout << "new: "; ssp.print_event(ev_new);
								cout << ind_ev_samp.illegal << "illegal" << endl;
								
								if(false && ind_ev_samp.illegal){
									ind_ev_samp.print_ind_obs_timeline();
									emsg("stop");
								}
							}
					
							if(ind_ev_samp.illegal == true) nfa++;
							else{
								if(testing == true){ // Diagnostic
									auto prob = ind_ev_samp.sample_events_prob(ev_new);
									if(dif(probif,prob,DIF_THRESH)){
										state.add_alg_warn("sampler different here");
									}
								}
								
								auto ev_store = ind.ev;
								
								auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
								
								if(!uii.success){
									nfa++;
									state.restore_back();
								}
								else{
									if(pl){	
										cout << "update: "; ssp.print_event(ev_new);
									}
									
									ind_ev_samp.generate_ind_obs_timeline();
										
									auto probfi = ind_ev_samp.sample_events_prob(ev_store);
										 
									auto al = calculate_al(uii.like_ch,uii.dprob+probfi-probif);
								
									if(pl) cout << al << "al" << endl;	
								
									if(ran() < al){
										if(pl) cout << "ac ind" << endl;
										nac++; if(burn){ if(event_dif(ev_store,ind.ev)) isp.nac++;}
										state.accept_update_ind(uii);
									}
									else{ 
										if(pl) cout << "reject" << endl;
										state.restore_back();
									}
									
									if(pl){	
										cout << "finish: "; ssp.print_event(ind.ev);
									}
								}
								
								if(pl) state.check(" indupdate");
							}
							
							if(burn) ind_obs_prob_update(isp);
						}
					}
				}
			}
		}
	}
}


/// Performs a resimulation proposal update for an observed individual 
void Proposal::resimulate_ind_obs(State &state)
{
	//if(skip_proposal(0.5)) return;
	 
	auto pl = false;
	auto burn = burn_info.on;

	auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	
	if(sp.nindividual_in == 0) return;

	IndEvSampler ind_ev_samp(ssp.markov_eqn_vari,ssp.individual,model.details,sp,ssp.obs_eqn_value,ssp.obs_trans_eqn_value,model.eqn,state.genetic_value.inf_node,state.param_val.precalc,state.popcomb_t);
		
	
	for(auto i = 0u; i < sp.nindividual_in; i++){	
		const auto &indd = sp.individual[i];
		
		if(indd.simulation_needed){
			auto &isp = ind_sim_prob[i];
			if(ran() < isp.prob){
				auto &ind = ssp.individual[i];
				
				auto probif = 0.0, probfi = 0.0;
				
				auto e_init = ind_ev_samp.resample_init_event(i,probif);
		
				//if(pl){
					//cout << endl << endl << ind.name << "ind" << endl; 
					//cout << "older: "; ssp.print_event(ind.ev); 
				//}
						
				auto ev_new = ind_ev_samp.simulate_events(i,e_init,probif,indd.trig_ev_ref);
				
				ntr++; if(burn) isp.ntr++;
				if(ind_ev_samp.illegal){
					nfa++;
				}
				else{
					if(testing == true){ // Diagnostic
						auto prob = ind_ev_samp.resample_init_event_prob(i,e_init) + ind_ev_samp.simulate_events_prob(i,ev_new,indd.trig_ev_ref);
						if(dif(probif,prob,THRESH_EXPAND*DIF_THRESH)){
							stringstream ss;
							ss << probif << " " << prob << "prob" << endl;
							ss << "old: " << ssp.print_event(ind.ev,true); 
							ss << "new: " << ssp.print_event(ev_new,true); 	
							state.add_alg_warn("sampler different here:"+ss.str());
						}
					}
					
					auto ev_store = ind.ev;	
					
					if(pl){
						cout << endl << endl << ind.name << "ind " << endl; 
						cout << "old: "; ssp.print_event(ind.ev);
						cout << "new: "; ssp.print_event(ev_new);
					}
					
					probfi += ssp.nm_obs_dprob(ind);
					auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
										
					if(!uii.success) nfa++;
					else{		
						probif += ssp.nm_obs_dprob(ind);
						
						probfi += ind_ev_samp.resample_init_event_prob(i,ev_store[0]) + 
											ind_ev_samp.simulate_events_prob(i,ev_store,indd.trig_ev_ref);

						auto al = calculate_al(uii.like_ch,uii.dprob+probfi-probif);

						if(pl) cout << al << " al try ind" << endl;
						if(ran() < al){ 
							if(pl) cout << "ac ind" << endl;
							nac++; if(burn){ if(event_dif(ev_store,ind.ev)) isp.nac++;}
							state.accept_update_ind(uii);		
						}
						else{ 
							if(pl) cout << "rej ind" << endl;
							state.restore_back();
						}
					}
					
					if(pl) state.check(" After ind prop");
				}
				
				if(burn) ind_obs_prob_update(isp);
			}
		}
	}
}


/// Performs resimulation proposal update for an observed individual in different classifications
void Proposal::resimulate_single_ind_obs(State &state)
{
	//if(skip_proposal(0.5)) return;
	
	auto pl = false;
	auto burn = burn_info.on;

	auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	
	if(sp.nindividual_in == 0) return;

	IndEvSampler ind_ev_samp(ssp.markov_eqn_vari,ssp.individual,model.details,sp,ssp.obs_eqn_value,ssp.obs_trans_eqn_value,model.eqn,state.genetic_value.inf_node,state.param_val.precalc,state.popcomb_t);
	
	for(auto i = 0u; i < sp.nindividual_in; i++){	
		const auto &indd = sp.individual[i];
		for(auto cl = 0u; cl < sp.ncla; cl++){
			if((indd.sample_needed[cl] || ssp.all_events_correct(i,cl) == false) && !sp.sink_exist[cl]){		
				auto &isp = ind_sim_prob_cl[i][cl];
				if(ran() < isp.prob){
					auto &ind = ssp.individual[i];
					
					const auto &trig = indd.cl_trig_ev_ref[cl];
					
					auto probif = 0.0, probfi = 0.0;
		
					if(pl){
						cout << endl << " " << endl << ind.name << "ind" << endl; 
						cout << "older: "; ssp.print_event(ind.ev);
						cout << cl << " cl" << endl;
					}
					
					auto ev_new = ind_ev_samp.simulate_single_events(i,cl,probif,trig);
			
					if(pl){
						cout << "newer: "; ssp.print_event(ev_new);
					}
					
					ntr++; if(burn) isp.ntr++;
					if(ind_ev_samp.illegal){
						nfa++;
					}
					else{
						if(testing == true){ // Diagnostic
							auto prob = ind_ev_samp.simulate_single_events_prob(i,cl,ev_new,trig);
							if(dif(probif,prob,DIF_THRESH)){
								//cout <<  probif << " " << prob << " prob" << endl;
								state.add_alg_warn("sampler different4");
							}
						}
						
						auto ev_store = ind.ev;	
						
						if(pl){
							cout << endl << " " << endl << ind.name << "ind" << endl; 
							cout << "old: "; ssp.print_event(ind.ev);
							cout << "new: "; ssp.print_event(ev_new);
						}
							
						probfi += ssp.nm_single_obs_dprob(cl,ind);	
						auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
								
						if(!uii.success) nfa++;
						else{
							probif += ssp.nm_single_obs_dprob(cl,ind);
							
							probfi += ind_ev_samp.simulate_single_events_prob(i,cl,ev_store,trig);
					
							auto al = calculate_al(uii.like_ch,uii.dprob+probfi-probif);
						
							if(pl) cout << al << " al try ind" << endl;
							if(ran() < al){
								if(pl) cout << "ac ind" << endl;
								nac++; if(burn){ if(event_dif(ev_store,ind.ev)) isp.nac++;}
								state.accept_update_ind(uii);
							}
							else{
								state.restore_back();
							}
						}
						
						//if(pl) state.check(" After ind prop");
					}
					
					if(burn) ind_obs_prob_update(isp);
				}
			}
		}
	}
}


/// Performs a resimulation proposal update for an unobserved individual 
void Proposal::resimulate_ind_unobs(State &state)
{
	auto pl = false;
	
	auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	
	if(sp.nindividual_obs == ssp.individual.size()) return;

	IndEvSampler ind_ev_samp(ssp.markov_eqn_vari,ssp.individual,model.details,sp,ssp.obs_eqn_value,ssp.obs_trans_eqn_value,model.eqn,state.genetic_value.inf_node,state.param_val.precalc,state.popcomb_t);
	
	const auto &so_samp = ssp.source_sampler;
	
	auto ic_type = sp.init_cond.type;
	auto copy_init = false;
	if(ic_type != INIT_POP_DIST && sp.contains_source == false) copy_init = true;
	
	vector <TrigEventRef> ste;
	
	for(auto i = sp.nindividual_obs; i < ssp.individual.size(); i++){	
		auto &ind = ssp.individual[i];
		
		if(pl){
			cout << endl << endl;
			cout << "older:"; ssp.print_event(ind.ev);
		}
		
		auto probif = 0.0, probfi = 0.0;
	
		auto copy = copy_init;
		//if(ic_type == INIT_POP_FIXED && ind.ev[0].tdiv == 0) copy = true;
		
		Event e_init;
		if(copy == true) e_init = ind.ev[0]; 
		else e_init = so_samp.sample(probif);
		auto ev_new = ind_ev_samp.simulate_events(i,e_init,probif,ste);
		
		ntr++;
		if(ind_ev_samp.illegal == true) nfa++;
		else{
			if(testing == true){                         // Diagnostic
				auto prob = ind_ev_samp.simulate_events_prob(i,ev_new,ste);
				if(copy == false) prob += so_samp.sample_prob(e_init);
				if(dif(probif,prob,THRESH_EXPAND*DIF_THRESH)){
					state.add_alg_warn("sampler different5");
				}
			}
			
			auto ev_store = ind.ev;			
			
			if(pl){
				cout << endl << endl << "Start";
				cout << "begin:"; ssp.print_event(ev_store);
				cout << "end:"; ssp.print_event(ev_new);
			}
			
			probfi += ssp.nm_obs_dprob(ind);		
			auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
								
			if(!uii.success) nfa++;
			else{
				probif += ssp.nm_obs_dprob(ind);
			
				probfi += ind_ev_samp.simulate_events_prob(i,ev_store,ste);
				if(copy == false) probfi += so_samp.sample_prob(ev_store[0]);
			
				auto al = calculate_al(uii.like_ch,uii.dprob+probfi-probif);
			
				if(pl) cout << al << " try ind" << endl;
				
				if(ran() < al){ 
					if(pl) cout << "ac ind" << endl;
					nac++;
					state.accept_update_ind(uii);	
				}
				else{
					state.restore_back();
				}	
			}
			if(pl) state.check("unobs ev");
		}
	}
}


/// Add and removes indiviual from the system
void Proposal::add_rem_ind(State &state)
{
	auto pl = false;
	
	const auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	const auto &so_samp = ssp.source_sampler;
	auto &inf_node = state.genetic_value.inf_node;
	
	IndEvSampler ind_ev_samp(ssp.markov_eqn_vari,ssp.individual,model.details,sp,ssp.obs_eqn_value,ssp.obs_trans_eqn_value,model.eqn,state.genetic_value.inf_node,state.param_val.precalc,state.popcomb_t);
	
	vector <Event> ev_empty;
	
	auto nobs = sp.nindividual_obs;
	
	// We need to keep track of the total number of source transition and observed number of source transitions
	
	auto Nso_obs = ssp.source_num(0,nobs);
	auto Nso_unobs = ssp.source_num(nobs,ssp.individual.size());
	
	ListMap unobs(nobs,ssp.individual.size());
	if(testing) unobs.check(ssp.individual.size()-nobs);

	vector <TrigEventRef> ste;

	for(auto loop = 0u; loop < 6; loop++){
		auto nunobs = unobs.list.size();
		state.back_init();
		
		string warn;
		int dN = normal_int_sample(si,warn);
		if(dN == UNSET) emsg("MCMC proposal problem: "+warn);
			
		auto Nso_unobs_new = Nso_unobs;
	
		if(dN != 0){
			ntr++;
			
			if(pl) cout << endl << endl << "Start" << endl;
				
			if(dN > 0){                                  // Adds individuals
				vector <unsigned int> i_store;
				
				Like like_ch;
				
				auto probif = 0.0;
				for(auto k = 0; k < dN; k++){
					auto i = ssp.add_individual(UNOBSERVED_IND);
					
					auto probif_st = probif;
					
					auto e_init = so_samp.sample(probif);
		
					auto ev_new = ind_ev_samp.simulate_events(i,e_init,probif,ste);

					if(pl){
						cout << endl << "New event add individual" << endl;					
						ssp.print_event(ev_new);
					}
					
					if(ind_ev_samp.illegal) emsg("Should not be illegal");
					
					if(testing == true){                     // Diagnostic
						auto prob = so_samp.sample_prob(e_init) +
            						ind_ev_samp.simulate_events_prob(i,ev_new,ste);
						if(dif(probif-probif_st,prob,DIF_THRESH)){
							state.add_alg_warn("sampler different4a");
						}
					}
			
					i_store.push_back(i);
					
					auto uii = state.update_ind(p_prop,i,ev_new,UP_MULTI,false);
					probif += ssp.nm_obs_dprob(ssp.individual[i]);
					
					if(ssp.source_ind(i)) Nso_unobs_new++;
					
					add_on_like(uii.like_ch,like_ch);
				}
				
				auto probfi = -factorial(nunobs+dN) + factorial(nunobs);
					
				// ADDITION
				// This assumes likelihood has a factor Nso_total!/Nso_unobs! implicitly included 
				// This was found to be neccesary, e.g. for a simple model with a source and some observed individuals
				if(Nso_unobs_new != Nso_unobs){
					probfi -= factorial(Nso_obs + Nso_unobs_new) - factorial(Nso_obs + Nso_unobs);
					probfi += factorial(Nso_unobs_new) - factorial(Nso_unobs); 	
				}
				
				auto al = calculate_al(like_ch,probfi-probif);
				
				if(pl) cout << al << "al add" << endl;
				if(ran() < al){ 
					if(pl) cout << "ac ind" << endl;
					nac++;
					state.accept(like_ch);
		
					for(auto i : i_store){
						unobs.add(i);
					}
					
					Nso_unobs = Nso_unobs_new;
					
					update_si(ACCEPT50); if(si > ADD_REM_IND_MAX) si = ADD_REM_IND_MAX;
				}
				else{
					state.restore_back();
					for(int k = dN-1; k >= 0; k--){
						auto i = i_store[k];	
						ssp.remove_individual(i,inf_node);
					}
					update_si(REJECT); if(si < 1) si = 1;
				}
			}
			else{                                        // Removes individuals
				dN *= -1;
			
				if(int(nunobs) < dN){
					update_si(REJECT); if(si < 1) si = 1;
				}
				else{
					vector < vector <Event> > event_store;
					vector <unsigned int> i_store;

					Like like_ch;
				
					auto probif = -factorial(nunobs) + factorial(nunobs-dN);
				
					auto probfi = 0.0;
					for(auto k = 0; k < dN; k++){
						auto m = (unsigned int)(ran()*nunobs);
						auto i = unobs.list[m];
						unobs.remove(i);
						nunobs--;
						
						if(ssp.source_ind(i)) Nso_unobs_new--;
						
						auto ev_store = ssp.individual[i].ev;
						i_store.push_back(i);
						
						if(pl){
							cout << endl << "Remove event individual" << endl;		
							ssp.print_event(ev_store);
						}
					
						const auto &e_init = ev_store[0];
						if(so_samp.enter_frac == 0 && e_init.type == ENTER_EV) emsg("prob sampA");
						if(so_samp.enter_frac == 1 && e_init.type != ENTER_EV) emsg("prob samp2");
							
						probfi += ssp.nm_obs_dprob(ssp.individual[i]);
						auto uii = state.update_ind(p_prop,i,ev_empty,UP_MULTI,false);
						add_on_like(uii.like_ch,like_ch);
					
						probfi += so_samp.sample_prob(ev_store[0]) + 
						       ind_ev_samp.simulate_events_prob(i,ev_store,ste);
						
						event_store.push_back(ev_store);			
					}		
					
					// ADDITION
					// This assumes likelihood has a factor Nso_total!/Nso_unobs! implicitly included 
					// This was found to be neccesary, e.g. for a simple model with a source and some observed individuals
					if(Nso_obs != 0 && Nso_unobs_new != Nso_unobs){
						probif += factorial(Nso_obs + Nso_unobs_new) - factorial(Nso_obs + Nso_unobs);
						probif -= factorial(Nso_unobs_new) - factorial(Nso_unobs); 
					}
				
					auto al = calculate_al(like_ch,probfi-probif);
					
					if(pl) cout << al << "al remove" << endl;
					if(ran() < al){ 
						if(pl) cout << "ac ind" << endl;
						nac++;
						state.accept(like_ch);
						
						sort(i_store.begin(),i_store.end());   
						for(int k = dN-1; k >= 0; k--){
							auto i = i_store[k];
							unobs.remove_hole(i);
							ssp.remove_individual(i,inf_node);
						}
						
						Nso_unobs = Nso_unobs_new;
					
						update_si(ACCEPT50); if(si > ADD_REM_IND_MAX) si = ADD_REM_IND_MAX;
					}
					else{
						for(int k = dN-1; k >= 0; k--){
							auto i = i_store[k];
							unobs.add_hole(i);
						}
						state.restore_back();
						update_si(REJECT); if(si < 1) si = 1;
					}
				}				
			}
		}
		if(pl) state.check(" Add rem prop");
	}
	
	if(Nso_unobs != ssp.source_num(nobs,ssp.individual.size())) emsg("Source number problem");
	
	if(testing) unobs.check(ssp.individual.size()-nobs);
}


/// Add and removes single indiviual from the system (accounts for transmission tree)
void Proposal::add_rem_tt_ind(State &state)
{
	auto pl = false;
	
	const auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	const auto &so_samp = ssp.source_sampler;
	
	IndEvSampler ind_ev_samp(ssp.markov_eqn_vari,ssp.individual,model.details,sp,ssp.obs_eqn_value,ssp.obs_trans_eqn_value,model.eqn,state.genetic_value.inf_node,state.param_val.precalc,state.popcomb_t);
	
	auto &inf_node = state.genetic_value.inf_node;
	
	vector <Event> ev_empty;
	vector <TrigEventRef> ste;
	
	auto nobs = sp.nindividual_obs;
	
	auto Nso_obs = ssp.source_num(0,nobs);
	auto Nso_unobs = ssp.source_num(nobs,ssp.individual.size());
	
	for(auto loop = 0u; loop < 6; loop++){
		ntr++;
	
		auto Nso_unobs_new = Nso_unobs;
	
		if(ran() < 0.5){                               // Add individual	
			auto probif = 0.0;
			auto i = ssp.add_individual(UNOBSERVED_IND);
					
			auto e_init = so_samp.sample(probif);
			auto ev_new = ind_ev_samp.simulate_events(i,e_init,probif,ste);	
			
			if(ind_ev_samp.illegal) emsg("Should not be illegal");
		
			if(testing == true){                         // Diagnostic
				auto prob = so_samp.sample_prob(e_init) +
    				ind_ev_samp.simulate_events_prob(i,ev_new,ste);
				if(dif(probif,prob,DIF_THRESH)){
					state.add_alg_warn("sampler different4b");
				}
			}
		
			auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
								
			if(!uii.success) nfa++;
			else{	
				probif += ssp.nm_obs_dprob(ssp.individual[i]);
				if(ssp.source_ind(i)) Nso_unobs_new++;
			
				auto nunobs = ssp.individual.size()-nobs;
				auto probfi = -log(nunobs);
					
				// ADDITION
				// This assumes likelihood has a factor Nso_total!/Nso_unobs! implicitly included 
				// This was found to be neccesary, e.g. for a simple model with a source and some observed individuals
				if(Nso_obs != 0 && Nso_unobs_new != Nso_unobs){
					probfi -= factorial(Nso_obs + Nso_unobs_new) - factorial(Nso_obs + Nso_unobs);
					probfi += factorial(Nso_unobs_new) - factorial(Nso_unobs); 	
				}
				
				auto al = calculate_al(uii.like_ch,uii.dprob+probfi-probif);
				
				if(pl) cout << al << " al" << endl; 
				if(ran() < al){ 
					if(pl) cout << "ac ind" << endl;
					nac++;
					state.accept_update_ind(uii);		
					
					Nso_unobs = Nso_unobs_new;
					update_si(ACCEPT50);
				}
				else{
					state.restore_back();
					ssp.remove_individual(i,inf_node);
					update_si(REJECT); if(si < 1) si = 1;
				}
			}
		}
		else{                                          // Removes individual
			auto nunobs = ssp.individual.size()-sp.nindividual_obs;
			if(nunobs == 0) nfa++;
			else{
				auto i = sp.nindividual_obs + (unsigned int)(ran()*nunobs);
				if(ssp.source_ind(i)) Nso_unobs_new--;
						
				auto fl = false;                           // Checks to see for onward transmission
				for(const auto &ev : ssp.individual[i].ev){
					if(ev.inf_node_ref != UNSET){
						if(inf_node[ev.inf_node_ref].inf_ev.size() > 0){ fl = true; break;}
					}
				}
				
				if(fl == false){
					auto probif = log(1.0/nunobs);
					
					// ADDITION
					// This assumes likelihood has a factor Nso_total!/Nso_unobs! implicitly included 
					// This was found to be neccesary, e.g. for a simple model with a source and some observed individuals
					if(Nso_unobs_new != Nso_unobs){
						probif += factorial(Nso_obs + Nso_unobs_new) - factorial(Nso_obs + Nso_unobs);
						probif -= factorial(Nso_unobs_new) - factorial(Nso_unobs); 
					}
					
					auto probfi = 0.0;
						
					auto ev_store = ssp.individual[i].ev;
						
					const auto &e_init = ev_store[0];
					if(so_samp.enter_frac == 0 && e_init.type == ENTER_EV) emsg("prob sampB");
					if(so_samp.enter_frac == 1 && e_init.type != ENTER_EV) emsg("prob samp2");
							
					probfi += ssp.nm_obs_dprob(ssp.individual[i]);
						
					auto uii = state.update_ind(p_prop,i,ev_empty,UP_SINGLE);
								
					if(!uii.success) nfa++;
					else{	
					  // Is this right?
						probfi += so_samp.sample_prob(ev_store[0]) + 
						       ind_ev_samp.simulate_events_prob(i,ev_store,ste);
						
						auto al = calculate_al(uii.like_ch,uii.dprob+probfi-probif);
						
						if(pl) cout << al << " al" << endl;
						if(ran() < al){ 
							if(pl) cout << "ac ind" << endl;
							nac++;
							
							state.accept_update_ind(uii);	
												
							ssp.remove_individual(i,inf_node);
							Nso_unobs = Nso_unobs_new;
							update_si(ACCEPT50);
						}
						else{
							state.restore_back();
							update_si(REJECT); if(si < 1) si = 1;
						}
					}				
				}
			}
		}
		if(pl) state.check(" Add rem prop");
	}
	
	if(Nso_unobs != ssp.source_num(nobs,ssp.individual.size())) emsg("Source number problem");
}


/// Performs a Metropolis-Hastings proposal update for individual effects
void Proposal::MH_ie(State &state)
{	
	//if(skip_proposal(0.8)) return;
	
	auto pl = false;
	
	auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	
	const auto &inde = sp.ind_effect[ie_prop];
	
	auto in_me = false; 
	if(inde.markov_eqn_ref.size() > 0) in_me = true;
	
	auto in_nm = false; 
	if(inde.nm_trans_ref.size() > 0 || inde.nm_trans_incomp_ref.size() > 0) in_nm = true;
	
	auto in_pop = false;
	for(const auto &po : model.pop){
		for(auto ie_pop : po.ind_eff_mult){
			if(ie_pop == ie_prop) in_pop = true;
		}
	}
	
	auto in_transtree = false;
	if(sp.trans_tree){
		for(auto po : inde.pop_ref){
			for(const auto &pme : model.pop[po].markov_eqn_ref){
				auto &sp2 = model.species[pme.p];
				for(auto e : pme.list){
					if(sp2.markov_eqn[e].infection_trans) in_transtree = true;
				}
			}
		}
	}

	auto g = inde.index;
	auto num = inde.num;
	
	auto &iegs = ssp.ind_eff_group_sampler[g];

	auto var = iegs.omega[num][num];
	auto sd = sqrt(var);
	
	vector <double> store;
	vector <NMupdate> update_nm;
	
	for(auto i = 0u; i < ssp.individual.size(); i++){
		auto &ind = ssp.individual[i];
		if(pl) cout << "Individual: " << ind.name << endl;
		
		auto value_st = ind.ie[ie_prop];
		
		string warn;
		auto sd_samp = clip(sd*si,SD_MIN);
		auto d = normal_sample(0,sd_samp,warn);
		if(d == UNSET) emsg("Problem with MCMC proposal1: "+warn);
	
		auto value_prop = value_st + d;
		
		auto exp_old = ind.exp_ie[ie_prop];
		auto exp_prop = exp_clip(value_prop-0.5*var);
		
		auto factor = exp_prop/exp_old;
		
		Like like_ch;
		
		if(in_me == true){                       // If in a markov_eqn then updates likelihood
			store = ssp.likelihood_ie_change(i,ie_prop,factor,like_ch);	
		}
		
		if(in_pop == true){                // If in a population then updates likelihoods from that
			state.update_ie_population(p_prop,i,ie_prop,exp_prop-exp_old,like_ch.markov);
		}
		
		if(in_nm == true){                 // If in a nm_trans then updates likelihood
			update_nm = ssp.likelihood_ie_nm_trans_change(i,ie_prop,factor,state.popcomb_t,like_ch.nm_trans);	
		}
		
		if(in_transtree == true){
			state.update_ie_trans_tree(p_prop,i,ie_prop,exp_prop/exp_old,like_ch.markov);
		}
	
		auto dLi_ie = ssp.likelihood_indeff_change(i,ie_prop,value_prop,value_st);
	
		like_ch.ie += dLi_ie;
		auto al = calculate_al(like_ch,0);
	
		if(pl) cout << al << " al" << endl;
		ntr++;
		if(ran() < al){ 
			if(pl) cout << "ac ind" << endl;
			nac++;
			state.accept(like_ch);
			
			ind.ie[ie_prop] = value_prop;
			ind.exp_ie[ie_prop] = exp_prop;
			ssp.Li_ie[g] += dLi_ie;
			
			ssp.likelihood_ie_nm_trans_update(update_nm);
		
			if(inde.pop_ref.size() > 0) state.popnum_ind_recalc_w(p_prop,i);
			
			update_si(ACCEPT50_SMALL);
		}
		else{ 
			if(pl) cout << "rej ind" << endl;
			
			if(in_me == true){
				ssp.likelihood_ie_change_restore(i,ie_prop,factor,store);
			}
			
			if(in_pop == true){             // If in a population then updates likelihoods from that
				state.update_ie_population(p_prop,i,ie_prop,exp_old-exp_prop,like_ch.markov);
			}
			
			if(in_transtree == true){
				state.update_ie_trans_tree(p_prop,i,ie_prop,exp_old/exp_prop,like_ch.markov);
			}

			state.reject();
			update_si(REJECT_SMALL);
		}
		if(pl) state.check("ind ie prop");
	}
}


/// Performs a Metropolis-Hastings joint proposal update for individual effects and a variance
void Proposal::MH_ie_var(State &state)
{
	auto pl = false;
	
	auto &param_val = state.param_val;

	auto ps_fac = param_resample(param_val,state,false,true);
	
	if(ps_fac == UNSET){ update_si(REJECT); return;}
	
	auto like_ch = state.update_param(affect_like);

	auto al = calculate_al(like_ch,ps_fac-like_ch.ie);
	
	if(pl) cout << al << " al" << endl;
	
	ntr++;
	if(ran() < al){
		if(pl) cout << "accept" << endl;
		nac++;
		state.accept(like_ch);
		update_si(ACCEPT);
	}
	else{ 
		state.restore(affect_like);
		update_si(REJECT);
	}
	
	if(pl) state.check("covar ie");
}


/// Performs a Metropolis-Hastings joint proposal update for individual effects and a variance
void Proposal::MH_ie_var_cv(State &state)
{
	auto pl = false;//true;
	
	auto &param_val = state.param_val;
	auto &value = param_val.value;
	
	auto th = param_list[0];
	
	//auto val_st = value[th];
	
	auto ps_fac = param_resample(param_val,state,false,true);
	
	if(ps_fac == UNSET){ update_si(REJECT); return;}
	
	if(value[th] < TINY){ 
		param_val.restore(); 
		return;
	}
	
	auto like_ch = state.update_param(affect_like);

	auto al = calculate_al(like_ch,ps_fac-like_ch.ie);
	
	if(pl) cout << al << " al" << endl;
	ntr++;
	if(ran() < al){
		if(pl) cout << "accept" << endl;
		nac++;
		state.accept(like_ch);
		update_si(ACCEPT);
	}
	else{ 
		state.restore(affect_like);
		update_si(REJECT);
	}
	
	if(pl) state.check("covar ie");
}


/// Performs a Metropolis-Hastings joint proposal update for individual effects and a variance
void Proposal::MH_ie_covar(State &state)
{
	auto pl = false;

	auto &param_val = state.param_val;
		
	auto ps_fac = param_resample(param_val,state,false,true);
	
	if(pl){     
		cout << endl << endl;
		for(auto i : param_val.value_ch){
			cout <<model.param_vec_name(i) << " " << param_val.value_old[i] << " -> " << param_val.value[i] << endl;
		}
	}
	
	if(ps_fac == UNSET){ update_si(REJECT); return;}

	auto like_ch = state.update_param(affect_like);
	
	if(pl) print_like(like_ch);

	auto al = calculate_al(like_ch,ps_fac-like_ch.ie);
	
	if(pl) cout << al << " al" << endl;
	
	ntr++;
	if(ran() < al){ 
		if(pl) cout << "ac" << endl;
		nac++;
		state.accept(like_ch);
		update_si(ACCEPT);
	}
	else{ 
		state.restore(affect_like);
		update_si(REJECT);
	}
	if(pl) state.check("uuu");
}


/// Proposals which jointly changes parameter and events
void Proposal::param_event_joint(Direction dir, State &state)
{
	auto pl = false;
	
	auto th = param_list[0];
	
	auto &param_val = state.param_val;
	auto &value = param_val.value;
	
	auto val_st = value[th];
	
	auto ps_fac = param_resample(param_val,state);

	if(ps_fac == UNSET){ nfa++; update_si(REJECT); return;}
	
	ntr++; 	

	auto illegal = false;

	auto fac = value[th]/val_st;
	if(fac < 0) illegal = true;

	const auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];

	// Finds new events 	
	double tmin = 0, tmax = model.details.T;
	
	vector < vector <Event> > ev_new, ev_old;
	vector < vector <IncompNMTransRef> > incomp_ref_old, incomp_ref_new;
	
	vector <unsigned int> ind_list;
	auto factor = 1.0;

	auto incomp_fl = false; if(sp.nm_flag && dir == FORWARD) incomp_fl = true;
		
	for(auto i = 0u; i < ssp.individual.size(); i++){
		const auto &ind = ssp.individual[i];
	
		auto event = ind.ev;
		
		auto cl_sel = UNSET;
		
		switch(dir){
		case FORWARD:  // Scales selected trans and shift all events after
			{
				double sh = UNSET;
				for(auto e = 1u; e < event.size(); e++){
					auto &ev = event[e];
						
					if((ev.type == M_TRANS_EV || ev.type == NM_TRANS_EV) && tr_change[ev.tr_gl]){
						if(sh != UNSET || ev.observed) illegal = true; 
						else{
							auto e_origin = ev.e_origin;
							if(ev.type == M_TRANS_EV) e_origin = get_event_before(e,event);
							
							sh = (ev.tdiv-ind.ev[e_origin].tdiv)*(fac-1);
							
							ev.tdiv += sh;
							if(ev.tdiv > tmax) illegal = true;
							cl_sel = ev.cl;
						}
					}
					else{
						if(ev.cl == cl_sel){
							if(ev.observed) illegal = true;
							ev.tdiv += sh;
						}
					}
				}
			}
			break;
	
		case FORWARD_SQ:
			{
				auto tend = tmax;
				
				double fac_squash = UNSET; 
				
				for(auto e = 1u; e < event.size(); e++){
					auto &ev = event[e];
						
					if((ev.type == M_TRANS_EV || ev.type == NM_TRANS_EV) && tr_change[ev.tr_gl]){
						if(fac_squash != UNSET || ev.observed) illegal = true; 
						else{
							auto e_origin = ev.e_origin;
							if(ev.type == M_TRANS_EV) e_origin = get_event_before(e,event);
							
							auto sh = (ev.tdiv-ind.ev[e_origin].tdiv)*(fac-1);
							fac_squash = (tend-(ev.tdiv+sh))/(tend-ev.tdiv);
							
							if(fac_squash <= 0) illegal = true;
				
							ev.tdiv += sh;
							cl_sel = ev.cl;
						}
					}
					else{
						if(ev.cl == cl_sel){
							if(ev.observed) illegal = true;
							ev.tdiv = tend-(tend-ev.tdiv)*fac_squash;
							factor *= fac_squash;
						}
					}
				}
			}
			break;
			
		case BACKWARD_SQ:
			{	
				double fac_squash = UNSET; 
				
				for(int e = event.size()-1; e >= 0; e--){
					auto &ev = event[e];
						
					if((ev.type == M_TRANS_EV || ev.type == NM_TRANS_EV) && tr_change[ev.tr_gl]){
						if(fac_squash != UNSET) illegal = true; 
						else{
							auto e_origin = ev.e_origin;
							if(ev.type == M_TRANS_EV) e_origin = get_event_before(e,event);
							
							auto t_ori = ind.ev[e_origin].tdiv;
							auto sh = (ev.tdiv-t_ori)*(fac-1);
							fac_squash = (t_ori-tmin-sh)/(t_ori-tmin);
							
							if(fac_squash <= 0) illegal = true; 
							
							cl_sel = ev.cl;
						}
					}
					else{
						if(ev.cl == cl_sel){
							ev.tdiv = tmin+(ev.tdiv-tmin)*fac_squash;
							factor *= fac_squash;
						}
					}
				}
			}
			break;
	
		default: emsg("Should not be here10");
		}
		
		if(illegal) break;
		
		if(cl_sel != UNSET){
			ind_list.push_back(i);
			ev_new.push_back(event);
		}
	}
	
	if(illegal){ nfa++; update_si(REJECT); return;}

	ssp.remove_all_event_ref(ind_list);
	if(incomp_fl) ssp.remove_all_nmincomp_ref(ind_list);

	for(auto j = 0u; j < ind_list.size(); j++){
		ssp.make_consistent(ev_new[j]);
		
		const auto &ind = ssp.individual[ind_list[j]];
		ev_old.push_back(ind.ev);
		if(incomp_fl){
			auto inrefnew = ind.incomp_ref;
			incomp_ref_old.push_back(inrefnew);
			ssp.adjust_incomp_ref(inrefnew,ev_new[j]);
			incomp_ref_new.push_back(inrefnew);
		}
	}
	
	ssp.add_all_event_ref(ind_list,ev_new);
	if(incomp_fl) ssp.add_all_nmincomp_ref(ind_list,incomp_ref_new);

	// Update param
	
	auto like_ch = state.update_param(affect_like);
	
	double n = ind_list.size();

	auto al = calculate_al(like_ch,ps_fac + n*log(fac)+log(factor));
	
	if(pl) cout << al << " al" << endl;
		
	if(ran() < al){ 
		if(pl) cout << "accept" << endl;
		nac++;
			
		state.accept(like_ch);
		update_si(ACCEPT);
	}
	else{ 
		if(pl) cout << "reject" << endl;
		
		state.restore(affect_like);
		
		ssp.remove_all_event_ref(ind_list);
		ssp.add_all_event_ref(ind_list,ev_old);
	
		if(incomp_fl){
			ssp.remove_all_nmincomp_ref(ind_list);
			ssp.add_all_nmincomp_ref(ind_list,incomp_ref_old);
		}
		
		update_si(REJECT);
	}

	if(pl) state.check("ev");
}


/// Proposal which changes init_cond fractions
void Proposal::init_cond_frac(State &state)
{
	const auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	const auto &ic = sp.init_cond;
	auto &icv = ssp.init_cond_val;
	auto C = sp.comp_gl.size();
	
	auto foc_cl = ic.focal_cl;

	if(foc_cl == UNSET){
		auto alp = ic.alpha;
		for(auto c = 0u; c < C; c++){
			if(alp[c] != ALPHA_ZERO) alp[c] += icv.cnum[c];
		}
		icv.frac = dirichlet_sample(alp);
	}
	else{
		auto alp_focal = ic.alpha_focal;
		
		for(auto cgl = 0u; cgl < C; cgl++){
			const auto &co = sp.comp_gl[cgl];
			auto n = icv.cnum[cgl];
			if(n != 0){
				for(auto cl = 0u; cl < sp.ncla; cl++){
					if(cl != foc_cl){
						auto c = co.cla_comp[cl];
						if(alp_focal[cl][c] != ALPHA_ZERO) alp_focal[cl][c] += n;
					}
				}
			}
		}
			
		for(auto cl = 0u; cl < sp.ncla; cl++){
			if(cl != foc_cl){	
				icv.frac_focal[cl] = dirichlet_sample(alp_focal[cl]);
			}
		}
		
		icv.frac_comb = model.frac_combine(p_prop,icv.frac_focal);
	}
	
	ssp.likelihood_init_cond(state.like.init_cond);
	state.prior_init_cond(state.like.init_cond_prior);
}


/// Calculates acceptance probability base don changes in likelihoods
double Proposal::calculate_al(const Like &like_ch, double dprob) const
{						
	return calc_al(like_ch,dprob,burn_info);
}


/// Gets information about direct sampling
string Proposal::proposal_warning() const
{ 
	if(false){ // TURN OFF
		if(type == DIRECT_SAMPLE_PROP){
			stringstream ss;
		
			ss << model.param_vec_name(param_list[0]) << ": " << print_ac(nac,ntr);
			return ss.str();
		}
	}
	
	return "";
}


/// Provides diagnostic information about the proposals
string Proposal::diagnostics(double total_time) const
{
	stringstream ss;	
  ss << setprecision(3);
	
	if(!on) ss << "<Switched off>" << endl;
	
	ss << "Prob: " << prop_prob << "  ";
	
	string rg_obs="";
	switch(regraft_obs_type){
	case RG_OBS: rg_obs = " (RG)"; break;
	case RG_OBS2: rg_obs = " (RG2)"; break;
	case RG_OBS3: rg_obs = " (RG3)"; break;
	case RG_NOT_SET: break;
	}
	
	switch(type){
	case TRANS_TREE_PROP:
		{
			ss << "Transmission tree proposal: " << rg_obs << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << endl;  
		}
		break;
		
	case LOCAL_TRANS_TREE_PROP:
		{
			ss << "Local transmission tree proposal: " << rg_obs << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << endl;  
		}
		break;
		
	case MAXIMISE_GEN_OBS_PROP:
		{
			ss << "Maximise genetic obs tree proposal: " << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << endl;  
		}
		break;
		
	case LOCAL_MAXIMISE_GEN_OBS_PROP:
		{
			ss << "Local Maximise genetic obs tree proposal: " << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << endl;  
		}
		break;
		
	case TRANS_TREE_SWAP_INF_PROP:
		{
			ss << "Transmission tree swap inf proposal: " << endl;
			if(ntr == 0) ss << "No proposals";
			else{
				ss << print_ac(nac,ntr-nfa);
				ss << print_fa(nfa,ntr);
			}
			ss << endl;  
		}
		break;
		
	case TRANS_TREE_SWAP_INF_EV_PROP:
	case TRANS_TREE_SWAP_INF_EV_PROP2:
		{
			ss << "Transmission tree swap inf ev proposal ";
			
			if(type == TRANS_TREE_SWAP_INF_EV_PROP) ss << "(selected by number)";
			else ss << "(selected by time)";
			ss << endl;
			
			auto ntr_tot = 0u, nac_tot = 0u, nfa_tot = 0u;
			for(const auto &ts : trans_swap_inf_info){
				ntr_tot += ts.ntr;
				nac_tot += ts.nac;
				nfa_tot += ts.nfa;
			}
			
			if(ntr_tot == 0) ss << "No proposals";
			else{
				ss << print_ac(nac_tot,ntr_tot-nfa_tot);
				ss << print_fa(nfa_tot,ntr_tot);
				
				{
					stringstream ss2;
					for(auto j = 0u; j < trans_swap_inf_info.size(); j++){
						const auto &ts = trans_swap_inf_info[j];
						if(ts.ntr > 0){
							if(ss2.str() != "") ss2 << ", ";
							ss2 << j << ":" << ts.nac << "/" << ts.ntr-ts.nfa;
						}						
					}
					auto te = "("+ss2.str()+")";
					ss << trunc(te,40);
				}
			}
			ss << endl;  
		}
		break;
		
	case TRANS_TREE_MUT_PROP:
		{
			ss << "Transmission tree mutation proposal: " << endl;
			if(ntr == 0) ss << "No proposals";
			else	ss << print_ac(nac,ntr) << " Size:" << si;	
			ss << endl;  
		}
		break;
		
	case TRANS_TREE_MUT_ORIGIN_PROP:
		{
			ss << "Transmission tree origin mutation proposal: " << endl;
			if(ntr == 0) ss << "No proposals";
			else	ss << print_ac(nac,ntr) << " Size:" << si;	
			ss << endl;  
		}
		break;
		
	case TRANS_TREE_MUT_SAMPLE_PROP:
		{
			ss << "Transmission tree mutation sampler: " << endl;
			if(ntr == 0) ss << "No proposals";
			else	ss << print_ac(nac,ntr);	
			ss << endl;  
		}
		break;
		
	case TRANS_TREE_MUT_LOCAL_PROP:
		{
			ss << "Transmission tree local mutation proposal: " << endl;
			for(auto loop = 0u; loop < GEN_UPDATE_MAX; loop++){
				if(loop != 0) ss << endl;
				auto type = GenBranchUpdate(loop);
				switch(type){
				case OBS_GEN_UPDATE: ss << "Obs"; break;
				case SINGLE_BRANCH: ss << "Single branch"; break;
				case TWO_BRANCH1: ss << "Two branch1"; break;
				case TWO_BRANCH2: ss << "Two branch2"; break;
				case TWO_BRANCH3: ss << "Two branch3"; break;
				case TWO_BRANCH4: ss << "Two branch4"; break;
				case TWO_BRANCH5: ss << "Two branch5"; break;
				case TWO_BRANCH6: ss << "Two branch6"; break;
				case ORIGIN_GEN_UPDATE: ss << "Origin"; break;
				default: emsg("not opt"); break;
				}
				ss << " - ";
				const auto &gmi = gen_mut_info[type];
				if(gmi.ntr == 0) ss << "No proposals";
				else ss << print_ac(gmi.nac,gmi.ntr) << " Size:" << gmi.si;	
			}
			ss << endl;  
		}
		break;
		
		
	case PARAM_PROP: case DIRECT_SAMPLE_PROP:
	case LOG_PARAM_PROP: 
	case DET_PARAM_PROP: case DET_LOG_PARAM_PROP:
		{
			switch(type){
			case PARAM_PROP: case DET_PARAM_PROP: ss << "Parameter proposal: "; break;
			case DIRECT_SAMPLE_PROP: ss << "Direct parameter proposal: "; break;
			case LOG_PARAM_PROP: case DET_LOG_PARAM_PROP: ss << "Log-parameter proposal: "; break;
			default: emsg("Not here"); break;
			}
			
			for(auto i = 0u; i < param_list.size(); i++){
				auto th = param_list[i];
				if(i != 0) ss << ", ";
				ss << model.param_vec_name(th); 
			}
			ss << endl;
			if(ntr == 0) ss << "No proposals";
			else{
				ss << print_ac(nac,ntr);
				if(type != DIRECT_SAMPLE_PROP) ss << " Size:" << si;
			}
			ss << endl;
		}
		break;
		
	case BERNOULLI_PROP: case DET_BERNOULLI_PROP: 
		{
			ss << "Bernoulli proposal: " << model.param_vec_name(param_list[0]) << endl;
			if(ntr == 0) ss << "No proposals";
			else{
				ss << print_ac(nac,ntr);
			}
			ss << endl;
		}
		break;
	
	case PAR_EVENT_FORWARD_PROP: case PAR_EVENT_FORWARD_SQ_PROP:
	case PAR_EVENT_BACKWARD_SQ_PROP:
		{
			switch(type){
			case PAR_EVENT_FORWARD_PROP: ss << "Parameter event forward proposal: "; break;
			case PAR_EVENT_FORWARD_SQ_PROP: ss << "Parameter event forward squash proposal: "; break;
			case PAR_EVENT_BACKWARD_SQ_PROP: ss << "Parameter event backward squash proposal: "; break;
			default: emsg("not here"); break;
			}
				
			for(auto i = 0u; i < param_list.size(); i++){
				auto th = param_list[i];
				if(i != 0) ss << ", ";
				ss << model.param_vec_name(th); 
			}
			ss << endl;
			if(ntr == 0) ss << "No proposals";
			else{
				ss << print_ac(nac,ntr) << " Size:" << si;
			}
			ss << endl;
		}
		break;
		
	case MBP_PROP: case LOG_MBP_PROP:
		{
			if(type == MBP_PROP) ss << "Type I MBP parameter proposal: ";
			else ss << "Type I LOG-MBP parameter proposal: ";
			for(auto i = 0u; i < param_list.size(); i++){
				auto th =  param_list[i];
				if(i != 0) ss << ", ";
				ss << model.param_vec_name(th); 
			}
			ss << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;
			ss << endl;
		}
		break;
	
	case MBP_BERNOULLI_PROP:
		{
			if(type == MBP_PROP) ss << "MBP bernoulli proposal: ";
			ss << model.param_vec_name(param_list[0]) << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << endl;
		}
		break;
		
	case MBPII_PROP:
		{
			ss << "Type II MBP proposal for species " << model.species[p_prop].name << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Probability:" << si;
			ss << endl;
		}
		break;
		
	case MBP_IC_POP_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "MBP proposal initial population for species "  << sp.name;
			ss << " for " << sp.cla[cl_prop].name << " compartment " << sp.cla[cl_prop].comp[c_prop].name << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;
			ss << endl;
		}
		break;
		
	case MBP_IC_POPTOTAL_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "MBP proposal total initial population for species "  << sp.name << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;
			ss << endl;
		}
		break;
		
	case MBP_IC_RESAMP_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "MBP proposal for resampling init_cond for species " << sp.name << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;
			ss << endl;
		}
		break;
		
	case DET_IC_POP_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "deterministic proposal initial population for species "  << sp.name;
			ss << " for " << sp.cla[cl_prop].name << " compartment " << sp.cla[cl_prop].comp[c_prop].name << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;
			ss << endl;
		}
		break;
		
	case DET_IC_POPTOTAL_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "deterministic proposal total initial population for species "  << sp.name << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;
			ss << endl;
		}
		break;
		
	case DET_IC_RESAMP_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "deterministic proposal for resampling init_cond for species " << sp.name << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;
			ss << endl;
		}
		break;
		
	case INIT_COND_FRAC_PROP:
		{
			const auto &sp = model.species[p_prop];
			ss << "Proposal for init_cond fractions: "  << sp.name << endl;
		}
		break;
		
	case IND_EVENT_TIME_PROP: case IND_MULTI_EVENT_PROP: case IND_EVENT_RESAMPLE_PROP: 
		{
			const auto &sp = model.species[p_prop];
			
			switch(type){
			case IND_EVENT_TIME_PROP: ss << "Individual event proposals "; break;
			case IND_MULTI_EVENT_PROP: ss << "Individual multi-event proposals "; break;
			case IND_EVENT_RESAMPLE_PROP: ss << "Individual event resample proposals "; break;
			default: emsg("Not"); break;
			}
			
			ss << rg_obs << endl;
			
			vector < vector < vector <double> > > ac_list,  fa_list, si_list;
			ac_list.resize(sp.ncla); fa_list.resize(sp.ncla); si_list.resize(sp.ncla);
			for(auto cl = 0u; cl < sp.ncla; cl++){
				const auto &claa = sp.cla[cl];
				ac_list[cl].resize(claa.ntra); fa_list[cl].resize(claa.ntra); si_list[cl].resize(claa.ntra);
			}
		
			auto ntr_tot = 0u;
			for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
				const auto &tra = sp.tra_gl[tr];
				const auto &samp = ind_sampler[tr];
				if(samp.ntr > 0){
					ac_list[tra.cl][tra.tr].push_back((unsigned int) (100.0*samp.nac/(samp.ntr+TINY)));
					fa_list[tra.cl][tra.tr].push_back((unsigned int) (100.0*samp.nfa/(samp.ntr+TINY)));
					si_list[tra.cl][tra.tr].push_back(samp.si);
				}
				
				ntr_tot += samp.ntr;
			}
		
			if(ntr_tot == 0) ss << "No proposals" << endl;
			else{
				for(auto cl = 0u; cl < sp.ncla; cl++){
					const auto &claa = sp.cla[cl];
					for(auto tr = 0u; tr < claa.ntra; tr++){
						const auto &tra = claa.tra[tr];
						
						if(ac_list[cl][tr].size() > 0){
							
							ss << replace_arrow(tra.name) << "   ";
							ss << print_range("Acceptance",ac_list[cl][tr],false);
							ss << print_range("Fail",fa_list[cl][tr],false);
							if(type != IND_EVENT_RESAMPLE_PROP) ss << print_range("Size",si_list[cl][tr],true);
							ss << endl;
						}
					}
				}
			}
		}
		break;
		
	case IND_EVENT_ALL_PROP: 
		{
			const auto &sp = model.species[p_prop];
			
			ss << "Individual all event proposals" << rg_obs << endl;
			
			vector <double> ac_list, fa_list, si_list;
		
			auto ntot = 0u;
			for(auto i = 0u; i < sp.nindividual_obs; i++){
				const auto &samp = ind_sampler[i];
				if(samp.ntr > 0){
					ac_list.push_back((unsigned int) (100.0*samp.nac/(samp.ntr+TINY)));
					fa_list.push_back((unsigned int) (100.0*samp.nfa/(samp.ntr+TINY)));
					si_list.push_back(samp.si);
				}
				ntot += samp.ntr;
			}
		
			if(ntot == 0) ss << "No proposals" << endl;
			else{
				ss << print_range("Acceptance",ac_list,false);
				ss << print_range("Fail",fa_list,false);
				ss << print_range("Size",si_list,true);
				ss << endl;
			}
		}
		break;
	
	case IND_OBS_RESIM_PROP:
		{
			ss << "Individual resimulation proposals (for observed)";
		
			ss << rg_obs << ":" <<  endl;	
					
			if(ntr == 0) ss << "No proposals";
			else{
				ss << print_ac(nac,ntr);
				ss << print_fa(nfa,ntr);
				
				vector <double> prob_list;
				for(const auto &isp : ind_sim_prob){
					if(isp.done) prob_list.push_back(isp.prob);
					else prob_list.push_back(0);
				}
				
				ss << " Prob: " << tstr(mean(prob_list),3) << " (" << tstr(min(prob_list),3) << " - " << tstr(max(prob_list),3) << ")  ";
			}
			ss << endl;
		}
		break;
		
	case IND_OBS_SAMP_PROP:
	case IND_OBS_RESIM_SINGLE_PROP:
		{
			ss << "Individual ";
			switch(type){
			case IND_OBS_SAMP_PROP: ss << "sampler proposals (for observed)"; break;
			case IND_OBS_RESIM_SINGLE_PROP: ss << "resimulation single cl proposals (for observed)"; break;
			default: emsg("def op"); break;
			}
		
			ss << rg_obs << ":" << endl;	
			if(ntr == 0) ss << "No proposals";
			else{
				ss << print_ac(nac,ntr);
				ss << print_fa(nfa,ntr);
				
				const auto &sp = model.species[p_prop];
				for(auto cl = 0u; cl < sp.ncla; cl++){
					vector <double> prob_list;
					for(const auto &isp : ind_sim_prob_cl){
						if(isp[cl].done) prob_list.push_back(isp[cl].prob);
						else prob_list.push_back(0);
					}			
					ss << " " << sp.cla[cl].name << " prob: " << tstr(mean(prob_list),3) << " (" << tstr(min(prob_list),3) << " - " << tstr(max(prob_list),3) << ")  ";
				}
			}
			ss << endl;
		}			
		break;
		
	case IND_UNOBS_RESIM_PROP:
		{
			ss << "Individual resimulation proposals (for unobserved)"; 
	
			ss << ":" << endl;	
			if(ntr == 0) ss << "No proposals";
			else{
				ss << print_ac(nac,ntr);
				ss << print_fa(nfa,ntr);
			}
			ss << endl;
		}
		break;
		
	case IND_OBS_SWITCH_ENTER_SOURCE_PROP:
		ss << "Switch enter source prop" << rg_obs << endl;
		if(ntr == 0) ss << "No proposals";
		else ss << print_ac(nac,ntr);
		ss << endl;
		break;

	case IND_OBS_SWITCH_LEAVE_SINK_PROP:
		ss << "Switch leave sink prop" << rg_obs << endl;
		if(ntr == 0) ss << "No proposals";
		else ss << print_ac(nac,ntr);
		ss << endl;
		break;
		
	case CORRECT_OBS_TRANS_PROP:
		ss << "Correct obs trans prop" << endl;
		break;
		
	case IND_LOCAL_PROP: 
		{
			auto &claa = model.species[p_prop].cla[cl_prop];
			ss << "Individual local proposals for " << claa.name << rg_obs << ":" << endl;
			for(auto j = 0u; j < claa.swap_rep.size(); j++){
				const auto &si = swap_info[j];
				ss << replace_arrow(claa.swap_rep[j].name) << " ";
				if(si.ntr == 0) ss << "No proposals";
				else{
					ss << print_ac(si.nac,si.ntr2);
					ss << print_fa(si.nfa,si.ntr);
					ss << " Zero: " << (unsigned int) (100.0*si.nzero/(si.ntr+TINY)) << "%  ";
					ss << " Filt: " << (unsigned int) (100.0*si.nfilt/(si.ntr+TINY)) << "%  ";
				}
				ss << endl;
			}
		}
		break;
		
	case IND_ADD_REM_PROP: 
		{
			ss << "Individual add/remove proposals (for unobserved):" << endl;
			
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;;
			ss << endl;
		}
		break;
			
	case IND_ADD_REM_TT_PROP: 
		{
			ss << "Individual add/remove proposals with trans-tree (for unobserved):" << endl;
			
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << endl;
		}
		break;
		
	case IE_PROP:
		{
			auto ie_name = model.species[p_prop].ind_effect[ie_prop].name;
			ss << "Individual effect proposal for " << ie_name;
			ss << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;
			ss << endl;
		}
		break;
		
	case IE_VAR_PROP:
		{
			auto j = param_list[0];
			auto th = model.param_vec[j].th;
			auto name = model.param[th].name;
			auto ie_name = model.species[p_prop].ind_effect[ie_prop].name;

			ss << "Joint proposal on " << name << "_" << ie_name << "," << ie_name << " and " << ie_name;
			ss << endl;
			
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;
			ss << endl;
		}
		break;
		
	case IE_COVAR_PROP:
		{
			auto j = param_list[0];
			auto th = model.param_vec[j].th;
			auto ie_name = model.species[p_prop].ind_effect[ind_eff_group_ref.i].name;
			auto ie_name2 = model.species[p_prop].ind_effect[ind_eff_group_ref.j].name;
			auto name = model.param[th].name+"_"+ie_name+","+ie_name2;
		
			ss << "Joint proposal on " << name << " and "+ie_name+","+ie_name2;
			ss << endl;
			
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;
			ss << endl;
		}
		break;
		
	case IE_VAR_CV_PROP:
		{
			auto j = param_list[0];
			auto th = model.param_vec[j].th;
			auto ie_name = model.species[p_prop].ind_effect[ie_prop].name;
			auto name = model.param[th].name+"_"+ie_name+","+ie_name;
		
			ss << "Joint proposal on " << name << " and " << ie_name;
			
			ss << " chainging ";
			for(auto k = 1u; k < param_list.size(); k++){
				auto th = model.param_vec[param_list[k]].th;
				if(k != 1) ss << ",";
				ss << model.param[th].name;
			}
			ss << endl;
			
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr) << " Size:" << si;
			ss << endl;
		}
		break;
		
	case POP_ADD_REM_LOCAL_PROP: 
		{
			ss << "Population add/remove local proposals: ";
			for(auto tr : loc_samp.tr_list) ss << model.species[p_prop].tra_gl[tr].name << ",";
			ss << endl;
			
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << "  Window: " << loc_samp.win << endl;
		}
		break;
		
	case POP_MOVE_LOCAL_PROP: 
		{
			ss << "Population move local proposals:" << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << endl;
		}
		break;
		
	case POP_IC_LOCAL_PROP: 
		{
			ss << "Population init cond local proposals:" << endl;
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << "  Window: " << loc_samp.win << endl;
		}
		break;
		
	case POP_END_LOCAL_PROP: 
		{
			ss << "Population end local proposals:" << endl;
			
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << "  Window: " << loc_samp.win << endl;
		}
		break;
		
	case POP_SINGLE_LOCAL_PROP: 
		{
			ss << "Population single add/remove local proposals:" << endl;
			
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << endl;
		}
		break;
	
	case POP_IC_PROP: 
		{
			ss << "Population IC proposals:" << endl;
			
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << endl;
		}
		break;
		
	case POP_IC_SWAP_PROP: 
		{
			ss << "Population IC swap proposals:" << endl;
			
			if(ntr == 0) ss << "No proposals";
			else ss << print_ac(nac,ntr);
			ss << endl;
		}
		break;
	}

	ss << "CPU time: " << cpu_percent(timer[PROP_TIMER],total_time);
	//ss << "CPU time: " << 100*double(timer[PROP_TIMER])/total_time; 
	
	{
		auto t_precalc = timer[PARAM_RESAMPLE_TIMER]+timer[PARAM_IE_TIMER]+timer[PARAM_POP_TIMER]+timer[PARAM_TIMEDEP_TIMER]+timer[PARAM_CALC_TIMER];
		auto per = cpu_percent(t_precalc,total_time);
	
		if(per != "0%") ss << " (" << per << " from sample)";
	}
	ss << endl;
	
	return ss.str();
}


/// Switchs betweeen an enter and source event
void Proposal::switch_enter_source(State &state)
{
	auto pl = false;

	const auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];

	const auto &det = sp.details;
	double t_start = 0, t_end = det.T;
	const auto tlim = t_start+0.05*(t_end-t_start);
	
	for(auto i = 0u; i < sp.nindividual_obs; i++){
		const auto &indd = sp.individual[i];
		const auto &ind = ssp.individual[i];
		const auto &ev = ind.ev;
		const auto e_init = ev[0];
	
		if(indd.enter_ref == UNSET) emsg("enter_ref should be set");
		if(!sp.enter[indd.enter_ref].set){
			// Get the maximum time over which a swap could be done
			auto tmax = tlim;
			if(ev.size() > 1){
				if(ev[1].tdiv < tmax) tmax = ev[1].tdiv; 
			}
			
			if(indd.obs.size() > 0){
				const auto &ob = indd.obs[0];
				auto tma = ob.tdiv;
				if(indd.obs[0].not_alive){ // If there are not alive observation account for
					auto trange = ssp.source_time_range(indd);
					tma = trange.tdivmax;
				}
				
				if(tma < tmax) tmax = tma;
			}
		
			Event e_new;
			
			double dprob = UNSET;
			switch(e_init.type){
			case ENTER_EV:  // Switches from enter to source
				{
					auto c = e_init.c_after;
					auto tr = sp.cgl_tr_source[c];
					if(tr != UNSET){
						const auto &tra = sp.tra_gl[tr];
						
						auto t = t_start + ran()*(tmax-t_start);
						
						dprob = log(tmax-t_start);

						IndInfFrom inf_from;
						e_new = ssp.get_event(M_TRANS_EV,i,tr,UNSET,UNSET,tra.f,t,inf_from);
					}
				}
				break;
				
			case M_TRANS_EV:  // Swiches from source to enter
				if(e_init.observed == false && e_init.tdiv < tmax){
					const auto &tra = sp.tra_gl[e_init.tr_gl];
						
					dprob = -log(tmax-t_start);
					
					IndInfFrom inf_from;
					e_new = ssp.get_event(ENTER_EV,i,UNSET,UNSET,UNSET,tra.f,t_start,inf_from);
					e_new.observed = true;
				}
				break;
				
			default: emsg("Wrong start"); break;
			}
				
			if(dprob != UNSET){
				ntr++;
				
				auto ev_new = ev;
				ev_new[0] = e_new;
				
				if(pl){
					cout << endl << endl;
					cout << ind.name << endl;
					cout << "event old:" << endl; ssp.print_event(ind.ev);
					cout << "event new:" << endl; ssp.print_event(ev_new);
				}
			
				auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
								
				if(!uii.success) nfa++;
				else{		
					auto al = calculate_al(uii.like_ch,uii.dprob);
			
					if(pl) cout << i << " " <<  al << " al" << endl;
				
					if(ran() < al){
						if(pl) cout << " accept" << endl;
						nac++;
						state.accept_update_ind(uii);		
					}
					else{ 
						if(pl) cout << "reject" << endl;
						state.restore_back();
					}

					if(pl) state.check("ind prop switch enter source");
				}
			}
		}
	}
}


/// Switchs betweeen an leave and sink event
void Proposal::switch_leave_sink(State &state)
{
	auto pl = false;
	
	const auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];

	const auto &det = sp.details;
	double t_start = 0, t_end = det.T;
	const auto tlim = t_end-0.05*(t_end-t_start);
	
	for(auto i = 0u; i < sp.nindividual_obs; i++){
		const auto &indd = sp.individual[i];
		const auto &ind = ssp.individual[i];
		const auto &ev = ind.ev;
	
		// Get the maximum time over which a swap could be done
		auto tmin = tlim;
		if(indd.tdivmax > tmin) tmin = indd.tdivmax;
		
		vector <Event> ev_new;
		
		double dprob = UNSET;
		
		const auto &e_last = ev[ev.size()-1];
		auto c = e_last.c_after;
		if(c == UNSET){                 // Switches from sink to leave
			if(!e_last.observed && e_last.tdiv > tlim){		
				auto tt = ev[ev.size()-2].tdiv;
				if(tt > tmin) tmin = tt;
		
				dprob = -log(t_end-tmin);
			
				ev_new = ev;
				ev_new.pop_back();
			}
		}
		else{                            // Switches from leave to sink
			ev_new = ev;
			
			IndInfFrom inf_from;
			
			auto tr_gl = sp.cgl_tr_sink[c];
			if(tr_gl != UNSET){
				auto tt = e_last.tdiv;
				if(tt > tmin) tmin = tt;
			
				if(tmin < t_end){
					const auto &tra = sp.tra_gl[tr_gl];

					auto type = tra.ev_type; 
					auto t = tmin + ran()*(t_end-tmin);
					
					dprob = log(t_end-tmin);

					auto e_new = ssp.get_event(type,i,tr_gl,UNSET,UNSET,tra.f,t,inf_from);
					ev_new.push_back(e_new);
				}
			}
		}
		
		if(dprob != UNSET){
			if(pl){
				cout << endl << endl;
				cout << ind.name << endl;
				cout << "event old:" << endl; ssp.print_event(ind.ev);
				cout << "event new:" << endl; ssp.print_event(ev_new);
			}
								
			ntr++;
			
			auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
								
			if(!uii.success) nfa++;
			else{
				auto al = calculate_al(uii.like_ch,uii.dprob);
		
				if(pl) cout << i << " " <<  al << " al" << endl;
			
				if(ran() < al){
					if(pl) cout << " accept" << endl;
					nac++;
					state.accept_update_ind(uii);		
				}
				else{ 
					if(pl) cout << "reject" << endl;
					state.restore_back();
				}

				if(pl) state.check("switch leave sink");
			}
		}
	}
}


/// Tries to correct any observed transition events
void Proposal::correct_obs_trans_events(State &state)
{
	if(all_events_correct) return;
	
	const auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	
	all_events_correct = true;
	for(auto i = 0u; i < sp.nindividual_obs; i++){
		const auto &indd = sp.individual[i];
		const auto &ev = ssp.individual[i].ev;
		
		auto e = 0u;
		for(auto m = 0u; m < indd.obs.size(); m++){
			const auto &ob = indd.obs[m];
			switch(ob.type){
			case OBS_SINK_EV: case OBS_TRANS_EV:
				{
					auto t = ob.tdiv;
					while(e < ev.size() && ev[e].tdiv < t) e++;
					if(!(e < ev.size() && ev[e].tdiv == t)){
						switch(ob.type){
						case OBS_SINK_EV: enforce_add_sink(i,t,state); break;
						case OBS_TRANS_EV: enforce_add_trans(i,ob,state); break;
						default: break;
						}
						all_events_correct = false;
					}
				}
				break;	
			default: break;
			}
		}
	}
}


/// Tries to put a source at a given time
void Proposal::enforce_add_sink(unsigned int i, double t, State &state)
{
	const auto &sp = model.species[p_prop];
	auto &ssp = state.species[p_prop];
	
	const auto &ev = ssp.individual[i].ev;
	
	vector <Event> ev_new;
	auto e = 0u;
	auto c = UNSET;
	while(e < ev.size() && ev[e].tdiv < t){
		ev_new.push_back(ev[e]);
		c = ev[e].c_after;
		e++;
	}
	
	if(c != UNSET){
		auto tr = sp.cgl_tr_sink[c];
		if(tr != UNSET){
			const auto &tra = sp.tra_gl[tr];
			auto type = tra.ev_type;
		
			IndInfFrom inf_from;
			auto e = ssp.get_event(type,i,tr,UNSET,UNSET,tra.f,t,inf_from);
			
			ev_new.push_back(e);
			basic_ind_update(i,ev_new,state);
		}
	}
}


/// Tries to put a source at a given time
void Proposal::enforce_add_trans(unsigned int i, const ObsData &ob, State &state)
{
	auto &ssp = state.species[p_prop];	
	const auto &ev = ssp.individual[i].ev;
	
	auto t = ob.tdiv;
	
	auto e_mid = 0u; while(e_mid < ev.size() && ev[e_mid].tdiv) e_mid++;

	for(auto e = e_mid; e < ev.size(); e++){
		if(try_move_obs_trans_event(i,e,t,ob,ev,state)) return;
	}
	
	for(int e = int(e_mid)-1; e >= 0; e--){
		if(try_move_obs_trans_event(i,e,t,ob,ev,state)) return;
	}
}


/// Tries to move an event to an observed transition
bool Proposal::try_move_obs_trans_event(unsigned int i, unsigned int e, double t, const ObsData &ob, const vector <Event> &ev, State &state)
{
	const auto &eve = ev[e];
	if(eve.type != NM_TRANS_EV && eve.type != M_TRANS_EV) return false;
	
	auto trg = eve.tr_gl;
	
	auto &ssp = state.species[p_prop];
	
	if(ssp.get_trans_obs_prob(trg,ob) == 0) return false; 
	
	if(eve.tdiv > t){
		auto e_before = get_event_before(e,ev);
		if(e_before != UNSET) 
		if(ev[e_before].tdiv > t) return false;
	}
	else{
		auto e_after = get_event_after(e,ev);
		if(e_after != UNSET) 
		if(ev[e_after].tdiv < t) return false;
	}
	
	auto ev_new = ev;
						
	ssp.move_event(ev_new,e,t);
		
	auto ee = 0u; while(ee < ev_new.size() && ev_new[ee].tdiv < t) ee++;
	if(ee == ev_new.size()) emsg("Proble with ev new");
	ev_new[ee].observed = true;	
	
	basic_ind_update(i,ev_new,state);

	return true;
}


/// This provides a basic update of an individual to a new 
void Proposal::basic_ind_update(unsigned int i, vector <Event> &ev_new, State &state)
{
	auto pl = false;
	
	auto uii = state.update_ind(p_prop,i,ev_new,UP_SINGLE);
								
	if(uii.success){
		auto al = calculate_al(uii.like_ch,uii.dprob);

		if(pl) cout << i << " " <<  al << " al" << endl;

		if(ran() < al){
			if(pl) cout << " accept" << endl;
			state.accept_update_ind(uii);		
		}
		else{ 
			if(pl) cout << "reject" << endl;
			state.restore_back();
		}

		if(pl) state.check("basic ind");
	}
}


/// Stores old value of precalc
void PV::precalc_change(unsigned int i)
{
	if(precalc_old[i] == UNSET){
		precalc_old[i] = precalc[i]; 
		precalc_ch.push_back(i);
	}
}


/// Stores old value of precalc
void PV::value_change(unsigned int i)
{
	if(value_old[i] == UNSET){
		value_old[i] = value[i]; 
		value_ch.push_back(i);
	}
}


/// Restores parameters to previous values
void PV::restore()
{
	for(auto i : value_ch){
		value[i] = value_old[i];
		value_old[i] = UNSET;
	}

	for(auto i : precalc_ch){
		precalc[i] = precalc_old[i];
		precalc_old[i] = UNSET;
	}

	value_ch.clear();
	precalc_ch.clear();
}


/// Clears any change information
void PV::clear()
{
	for(auto i : value_ch) value_old[i] = UNSET;
	for(auto i : precalc_ch) precalc_old[i] = UNSET;
	
	value_ch.clear();
	precalc_ch.clear();
}

/// Checks all the values are unset
void PV::check()
{
	for(auto va : value_old){
		if(va != UNSET) emsg("value should be unset");
	}
	
	for(auto va : precalc_old){
		if(va != UNSET) emsg("precalc should be unset");
	}
}


/// Updates the system based on the proposal type
void Proposal::update(State &state)
{
	if(ran() > prop_prob) return;
	
	state.regraft_obs_type = regraft_obs_type;
	
	number++;
	
	timer[PROP_TIMER] -= clock();
	switch(type){
	case TRANS_TREE_PROP: state.trans_tree_proposal(burn_info,nac,ntr,false); break;                     // Tree proposals
	case LOCAL_TRANS_TREE_PROP: state.local_trans_tree_proposal(burn_info,nac,ntr,false); break; 
	case MAXIMISE_GEN_OBS_PROP: state.trans_tree_proposal(burn_info,nac,ntr,true); break; 
	case LOCAL_MAXIMISE_GEN_OBS_PROP: state.local_trans_tree_proposal(burn_info,nac,ntr,true); break; 
	case TRANS_TREE_SWAP_INF_PROP: state.trans_tree_swap_inf_proposal(burn_info,nfa,nac,ntr); break;
	case TRANS_TREE_SWAP_INF_EV_PROP: state.trans_tree_swap_inf_ev_proposal(burn_info,trans_swap_inf_info,false); break;
	case TRANS_TREE_SWAP_INF_EV_PROP2: state.trans_tree_swap_inf_ev_proposal(burn_info,trans_swap_inf_info,true); break;
	case TRANS_TREE_MUT_PROP: state.trans_tree_mut_proposal(burn_info,nac,ntr,si); break;
	case TRANS_TREE_MUT_ORIGIN_PROP: state.trans_tree_mut_origin_proposal(burn_info,nac,ntr,si); break;
	case TRANS_TREE_MUT_SAMPLE_PROP: state.trans_tree_mut_sample_proposal(burn_info,nac,ntr); break;
	case TRANS_TREE_MUT_LOCAL_PROP: state.trans_tree_mut_local_proposal(burn_info,gen_mut_info); break;
	
	case PARAM_PROP: MH(state); break;                                  // Parameter proposals
	case DIRECT_SAMPLE_PROP: direct_sample(state); break;      
	case LOG_PARAM_PROP: MH(state); break;            
	case BERNOULLI_PROP: MH(state); break;
	case DET_PARAM_PROP: param_det(state); break;
	case DET_LOG_PARAM_PROP: param_det(state); break;
	case DET_BERNOULLI_PROP: param_det(state); break;
	
	case IND_EVENT_TIME_PROP: MH_event(state); break;                   // Event proposals
	case IND_EVENT_RESAMPLE_PROP: MH_resample_event(state); break;         
	case IND_MULTI_EVENT_PROP: MH_multi_event(state);	break;
	case IND_EVENT_ALL_PROP: MH_event_all(state);	break;
	case IND_LOCAL_PROP: MH_ind_local(state); break;

	case IND_OBS_SAMP_PROP: sample_ind_obs(state); break;               // Resampling individual events
	case IND_OBS_RESIM_PROP: resimulate_ind_obs(state); break;
	case IND_OBS_RESIM_SINGLE_PROP: resimulate_single_ind_obs(state); break;
	case IND_UNOBS_RESIM_PROP: resimulate_ind_unobs(state); break;
	
	case IND_ADD_REM_PROP: add_rem_ind(state); break;                   // Adding / removing individuals
	case IND_ADD_REM_TT_PROP: add_rem_tt_ind(state); break;
	
	case DET_IC_POP_PROP: param_det(state); break;                      // Initial condition proposal
	case DET_IC_POPTOTAL_PROP: param_det(state); break;
	case DET_IC_RESAMP_PROP: param_det(state); break;
	case IND_OBS_SWITCH_ENTER_SOURCE_PROP: switch_enter_source(state); break;
	case IND_OBS_SWITCH_LEAVE_SINK_PROP: switch_leave_sink(state); break;
	case INIT_COND_FRAC_PROP: init_cond_frac(state); break;
	
	case MBP_PROP: mbp(state); break;                                   // Model-based proposals
	case LOG_MBP_PROP: mbp(state); break;
	case MBP_BERNOULLI_PROP: mbp(state); break;
	case MBPII_PROP: mbp(state); break;
	case MBP_IC_POP_PROP: mbp(state); break;
	case MBP_IC_POPTOTAL_PROP: mbp(state); break;
	case MBP_IC_RESAMP_PROP: mbp(state); break;
	
	case IE_PROP: MH_ie(state); break;                                  // Individual effect proposals
	case IE_VAR_PROP: MH_ie_var(state); break;
	case IE_COVAR_PROP: MH_ie_covar(state); break;
	case IE_VAR_CV_PROP: MH_ie_var_cv(state); break;
	
	case POP_ADD_REM_LOCAL_PROP: pop_add_rem_local(state); break;       // Local population proposals
	case POP_MOVE_LOCAL_PROP: pop_move_local(state); break;
	case POP_IC_LOCAL_PROP: pop_ic_local(state); break;
	case POP_END_LOCAL_PROP: pop_end_local(state); break;
	case POP_SINGLE_LOCAL_PROP: pop_single_local(state); break;
	case POP_IC_PROP: pop_ic(state); break;	
	case POP_IC_SWAP_PROP: pop_ic_swap(state); break;	
	
	case PAR_EVENT_FORWARD_PROP: param_event_joint(FORWARD,state); break; // Joint parameter / event proposals
	case PAR_EVENT_FORWARD_SQ_PROP: param_event_joint(FORWARD_SQ,state); break;
	case PAR_EVENT_BACKWARD_SQ_PROP: param_event_joint(BACKWARD_SQ,state); break;
	
	case CORRECT_OBS_TRANS_PROP:                                        // No longer used
		//correct_obs_trans_events(state); 
		break;
		
	default: break;
	}	
	
	state.regraft_obs_type = RG_NOT_SET;
		
	timer[PROP_TIMER] += clock();
}


/// Determines if a parameter proposal
bool Proposal::is_param_prop() const 
{
	switch(type){
	case PARAM_PROP: case DIRECT_SAMPLE_PROP:
	case LOG_PARAM_PROP: case BERNOULLI_PROP: 
	case DET_PARAM_PROP: case DET_LOG_PARAM_PROP: case DET_BERNOULLI_PROP: 
	case MBP_PROP: case LOG_MBP_PROP: case MBP_BERNOULLI_PROP:
		return true;
	
	default:
		return false;
	}
}

