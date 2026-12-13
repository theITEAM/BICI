// This deals with general state species functions and population-based updates

#include <string>
#include <sstream>
#include <iostream>
#include <fstream>
#include <cmath>
#include <algorithm>
 
using namespace std;

#include "state_species.hh"
#include "utils.hh"
#include "matrix.hh"

/// Initialises the state species
StateSpecies::StateSpecies(PV &param_val, const vector <double> &popcombw_value, const vector <Equation> &eqn, const Species &sp, const Model &model, const vector <unsigned int> &pop_affect_, Operation mode_, const double &dif_thresh, vector <double> &dpop, vector <unsigned int> &dpop_list, const bool &trans_tree_on) : source_sampler(sp.markov_eqn,sp.tra_gl,sp.comp_gl,model.details,sp.init_cond), rate_mean(), param_val(param_val), popcombw_value(popcombw_value), eqn(eqn), sp(sp), model(model), dif_thresh(dif_thresh), dpop(dpop), dpop_list(dpop_list), trans_tree_on(trans_tree_on)
{
	timer.resize(STSP_TIMER_MAX,0);
	
	pop_affect = pop_affect_;
	
	N = sp.markov_eqn.size();
	T = model.details.T;
	dt = model.details.dt;
	
	mode = mode_;
	
	nnode = sp.tra_markov_tree.node.size();
	//tra_markov_tree_rate.resize(nnode,UNSET);
	
	type = sp.type;
	
	initialise_arrays();
	reset_arrays();
	
	inconsistent_ind = true;
}


/// Initialises all arrays
void StateSpecies::initialise_arrays()
{	
	auto G = sp.tra_gl.size();

	switch(sp.type){
	case POPULATION:
		trans_num.resize(G);
		tnum_mean_st.resize(G);
		trans_num_f.resize(G);
		tnum_mean_st_f.resize(G);
		for(auto tr = 0u; tr < G; tr++){
			trans_num[tr].resize(T);
			tnum_mean_st[tr].resize(T);
			trans_num_f[tr].resize(T);
			tnum_mean_st_f[tr].resize(T);
		}
		break;
	
	case DETERMINISTIC:
		trans_num.resize(G);
		tnum_mean_st.resize(G);
		for(auto tr = 0u; tr < G; tr++){
			trans_num[tr].resize(T);
			tnum_mean_st[tr].resize(T);
		}
		break;
		
	case INDIVIDUAL:
		nm_trans_ev_ref.resize(sp.nm_trans.size());
		for(auto m = 0u; m < sp.nm_trans.size(); m++){
			nm_trans_ev_ref[m].resize(T);
		}
		
		nm_trans_incomp_ref.resize(sp.nm_trans_incomp.size());
		for(auto n = 0u; n < sp.nm_trans_incomp.size(); n++){
			nm_trans_incomp_ref[n].resize(T);
		}
		break;
	}
	
	Li_ie.resize(sp.ind_eff_group.size());
	
	Li_markov_pop.resize(G);
	
	pop_data_num.resize(sp.pop_data.size());
	pop_trans_data_num.resize(sp.pop_trans_data.size());

	if(type == INDIVIDUAL){
		pop_data_cgl.resize(sp.pop_data.size());
		for(auto i = 0u; i < sp.pop_data.size(); i++){
			pop_data_cgl[i].resize(sp.comp_gl.size());
		}
	}
	
	pop_trans_data_tgl.resize(sp.pop_trans_data.size());
	for(auto i = 0u; i < sp.pop_trans_data.size(); i++){
		pop_trans_data_tgl[i].resize(sp.tra_gl.size());
	}
	
	obs_eqn_value.resize(sp.obs_eqn.size());
	
	auto E = sp.obs_trans_eqn.size();
	obs_trans_eqn_value.resize(E);
	obs_trans_eqn_num.resize(E);
	auto all_time = seq_vec(T);
	for(auto i = 0u; i < E; i++){
		obs_trans_eqn_value[i].resize(T,0);
		obs_trans_eqn_num[i].resize(T,0);
	}
 
	rate_store_init();
}


/// Resets arrays
void StateSpecies::reset_arrays()
{
	auto G = sp.tra_gl.size();
	trans_num.clear(); trans_num.resize(G);
	tnum_mean_st.clear(); tnum_mean_st.resize(G);
	ind_sim_c.clear();
	cpop_st.clear();
	
	for(auto m = 0u; m < sp.nm_trans.size(); m++){
		for(auto ti = 0u; ti < T; ti++) nm_trans_ev_ref[m][ti].clear();
	}
	
	for(auto n = 0u; n < sp.nm_trans_incomp.size(); n++){
		for(auto ti = 0u; ti < T; ti++) nm_trans_incomp_ref[n][ti].clear();
	}
	
	tra_ind.clear();
	tra_ind.resize(sp.tra_gl.size());
	for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
		const auto &trg = sp.tra_gl[tr];
		auto &ti = tra_ind[tr];
		ti.indfac_sum = 0; if(trg.i == UNSET) ti.indfac_sum = 1;
		ti.nind = 0;
		ti.section.resize(TRA_IND_SECTION);
		for(auto i = 0u; i < TRA_IND_SECTION; i++){
			auto &sec = ti.section[i];
			sec.indfac_sum = 0;
			sec.max = 0;
		}
	}
	
	markov_eqn_vari.clear();
	markov_eqn_vari.resize(N);
	for(auto e = 0u; e < N; e++){
		auto &me_vari = markov_eqn_vari[e];
	
		me_vari.time_vari = sp.markov_eqn[e].time_vari;
		
		if(me_vari.time_vari == true){
			me_vari.dt = dt; 
			me_vari.div.resize(T);
			me_vari.value_t.resize(T);
		}		
		else{
			me_vari.dt = UNSET;
			me_vari.div.resize(1);
			me_vari.value_t.resize(1);
		}			
		
		const auto &me = sp.markov_eqn[e];
		const auto &eq = eqn[me.eqn_ref];
		me_vari.reg_store.resize(eq.calcu.size(),UNSET);
		
		//me_vari.indfac_sum = UNSET;
		//me_vari.value = UNSET;
		
		//me_vari.pop_change_t.resize(T,false);
	}
	
	tra_markov_tree_rate.clear();
	tra_markov_tree_rate.resize(nnode,0);
		
	trig_div.clear();
	trig_div.resize(T);
		
	type = sp.type;
	
	individual.clear();
	
	auto C = sp.comp_gl.size();
	
	cpop.clear();
	cpop.resize(C,0);	
	
	ti_sort = UNSET;
	
	// Initialises intervention data
	inter_data.clear();
	inter_data.resize(sp.intervention.size());
	
	// Places interventions on the time line
	for(auto i = 0u; i < sp.intervention.size(); i++){
		const auto &inter = sp.intervention[i];
		SimTrigEvent tri;
		tri.type = INTERVENTION_SIM_EV;
		tri.c = UNSET;
		tri.trg = UNSET;
		tri.i = i;
		for(auto t : inter.times){
			tri.tdiv = model.calc_tdiv(t)*ALMOST_ONE;
			auto ti = get_ti(tri.tdiv);
			trig_div[ti].ev.push_back(tri);
		}
	}
	
	// Places forced transition on the time line
	for(auto i = 0u; i < sp.forced_trans.size(); i++){
		const auto &ft = sp.forced_trans[i];
		SimTrigEvent tri;
		tri.type = FORCED_TRANS_SIM_EV;
		tri.c = UNSET;
		tri.trg = UNSET;
		tri.i = i;
		tri.tdiv = ft.tdiv;
		auto ti = get_ti(tri.tdiv);
	
		trig_div[ti].ev.push_back(tri);
	}
}


/// Initialises species ready for simulation be be performed
void StateSpecies::simulate_init()
{
	reset_arrays();
	
	ie_sampler_init();                            // Samples individual effects
}


/// Get an element from cinit_to_use 
unsigned int StateSpecies::get_cinit_to_use(vector <unsigned int> &cinit_to_use) const 
{
	if(cinit_to_use.size() == 0){
		emsg("The initial population is insufficiently large to accommodate the specified individuals."); 
	}
	
	auto j = (unsigned int)(ran()*cinit_to_use.size());
	auto c = cinit_to_use[j];
	if(j+1 < cinit_to_use.size()){
		cinit_to_use[j] = cinit_to_use[cinit_to_use.size()-1];
	}
	cinit_to_use.pop_back();
	
	return c;
}

						
/// Initialises individuals to be simulated
void StateSpecies::simulate_individual_init()
{
	// Loads observation equations (using in sampling individual initial state
	calculate_obs_eqn(seq_vec(obs_eqn_value.size()));
	
	auto C = sp.comp_gl.size();
		
	// If the initial distribution is set then works out which compartemnts have been used
	vector <unsigned int> cinit_to_use;
	auto cinit_to_use_fl = false;
	if(sp.type == INDIVIDUAL && sp.init_cond.type != INIT_POP_NONE){
		cinit_to_use_fl = true;
		for(auto c = 0u; c < C; c++){
			for(auto j = 0u; j < init_cond_val.cnum[c]; j++){
				cinit_to_use.push_back(c);
			}
		}
	}

	vector <unsigned int> pop_added(C,0);
	vector <unsigned int> unallocated;
	
	// Adds any individuals from the data
	for(auto i = 0u; i < sp.nindividual_obs; i++){
		const auto &ind = sp.individual[i];
		
		auto added_flag = false;
		
		if(i < sp.nindividual_in){		
			for(const auto &ev : ind.ev){
				auto t = ev.tdiv;
				
				if(t > 0){
					SimTrigEvent trig; trig.i = i; trig.tdiv = t;
					
					switch(ev.type){
					case ENTER_EV:
						trig.type = ENTER_SIM_EV;
						added_flag = true;
						trig.c = ind_sample_init_c(ind); trig.trg = UNSET;
						break;
						
					case LEAVE_EV:
						trig.type = LEAVE_SIM_EV;
						trig.c = UNSET; trig.trg = UNSET;
						break;
					
					case MOVE_EV:
						trig.type = MOVE_SIM_EV;
						trig.c = ev.move_c; trig.trg = ev.cl;
						break;
						
					default: emsg("event type not recog"); break;
					}	
					
					insert_trigger_event(trig);
				}
			}
			
			// Adds in event data (used during inference to set up initial state)
			for(auto m = 0u; m < ind.obs.size(); m++){
				const auto &ob = ind.obs[m];

				switch(ob.type){
				case OBS_TRANS_EV: case OBS_SOURCE_EV: case OBS_SINK_EV:
					{
						SimTrigEvent trig; 
						trig.type = DATA_TRANS_SIM_EV;
						trig.i = i; trig.tdiv = ob.tdiv; trig.c = m; trig.trg = UNSET;
						insert_trigger_event(trig);
						
						// Determines if individual is most likely to enter through an observed source
						if(added_flag == false){
							for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
								if(sp.tra_gl[tr].variety == SOURCE_TRANS){
									auto pr = like_trans_prob_obs(tr,ob);
									if(pr != LI_WRONG){ added_flag = true; break;}
								}
							}
						}						
					}
					break;

				default: break;
				}
			}
		}
		else{
			added_flag = true;
		}
		
		auto ii = add_individual(OBSERVED_IND,ind.name);
		
		// Directly adds ENTER_EV at start of simulation
		if(added_flag == false){                   // If individual not added then add at beginning
			if(ind.ev.size() > 0 && ind.ev[0].type == ENTER_EV){
				if(ind.ev[0].tdiv != 0) emsg("Should be at start");
				
				auto c = UNSET;
				switch(sp.init_cond.type){
				case INIT_POP_NONE: 
					c = ind_sample_init_c(ind); 
					break;
				
				case INIT_POP_FIXED: case INIT_POP_DIST: 
					{
						if(enter_flat_dist(ind) == false){
							if(sp.init_cond.type == INIT_POP_FIXED){
								run_error("Cannot have initial population specified as well as initial state of individuals."); 
							}
							else{
								run_error("Cannot have initial population distribution specified as well as initial state of individuals."); 
							}
						}							
						c = get_cinit_to_use(cinit_to_use);
					}
					break;
				}
				pop_added[c]++;
			
				IndInfFrom iif; if(sp.comp_gl[c].infected == true) iif.p = ENTER_INF;
			
				add_event(ENTER_EV,ii,UNSET,UNSET,UNSET,c,0,iif);
			}
			else{ 
				unallocated.push_back(ii);
			}
		}
	}

	ie_Amatrix_sampler_init();
	sample_ie_Amatrix();	
	
	if(sp.init_cond.type == INIT_POP_NONE){
		init_cond_val.cnum = pop_added;					
	}
	
	const auto &precalc = param_val.precalc;
	
	switch(type){
	case POPULATION: case DETERMINISTIC:
		set_init_cpop();
		break;

	case INDIVIDUAL:
		{
			// Deals with unallocated individuals
			if(unallocated.size() > 0){
				vector <SourceSamp> source_samp;           // Generates a sampler for the source
				auto sum = 0.0;
				for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
					const auto &tra = sp.tra_gl[tr];
				
					if(tra.i == UNSET){
						const auto &eq = eqn[tra.dist_param[0].eq_ref];
						auto value = 1.0;
						if(eq.pop_ref.size() == 0) value = eq.calculate_no_popcomb(0,precalc);
						
						if(value != 0){
							SourceSamp ss; ss.tr_gl = tr; ss.prob_sum = sum;
							source_samp.push_back(ss);
						}
					}
				}
				
				for(auto i : unallocated){
					if(cinit_to_use_fl && cinit_to_use.size() > 0){    // If individuals specified from initial condition then allocate
						auto c = get_cinit_to_use(cinit_to_use);						
						pop_added[c]++;
						
						IndInfFrom iif; if(sp.comp_gl[c].infected == true) iif.p = ENTER_INF;
						add_event(ENTER_EV,i,UNSET,UNSET,UNSET,c,0,iif);
					}
					else{
						const auto &ind = sp.individual[i];
						
						auto add_so = false;
						
						auto trange = source_time_range(ind);
						if(trange.tdivmin != 0) add_so = true;
						else{
							if(source_samp.size() > 0){
								if(ran() < 0.5) add_so = true;
							}
						}
					
						if(cinit_to_use_fl) add_so = true; // If the intial condition is correct we must add as source
						
						if(add_so){ // Adds individual as a source
							if(!sp.contains_source){
								if(cinit_to_use_fl){
									run_error("The initial sampled population size is insufficient to incorporate all observed individuals.");
								}
								else{								
									run_error("Not all inividuals can be added to the system.");
								}
							}
							
							add_ind_source(i,source_samp);
						}
						else{	      // Adds individual at start
							auto c = ind_sample_init_c(ind);
						
							pop_added[c]++;
					
							IndInfFrom iif; if(sp.comp_gl[c].infected == true) iif.p = ENTER_INF;
							add_event(ENTER_EV,i,UNSET,UNSET,UNSET,c,0,iif);
						}
					}
				}
				unallocated.clear();
			}
			
			// Any further individuals are set to unobserved
			if(cinit_to_use_fl && cinit_to_use.size() > 0){ 
				string pre = ""; if(sp.nindividual_obs > 0) pre = "UO ";
				
				if(sp.fix_effect.size() > 0){
					string st = "";
					for(const auto &fe : sp.fix_effect){
						if(st != "") st += ","; 
						st += fe.name;
					}
					run_error("Cannot add unspecified individuals for a model with fixed effect(s) '"+st+"'"); 
				}
					
				while(cinit_to_use.size() > 0){
					auto ii = add_individual(UNOBSERVED_IND);
						
					auto c = get_cinit_to_use(cinit_to_use);	
					
					IndInfFrom iif; if(sp.comp_gl[c].infected == true) iif.p = ENTER_INF;
				
					add_event(ENTER_EV,ii,UNSET,UNSET,UNSET,c,0,iif);
				}
			}
		}
		break;
	}
	
	if(unallocated.size() != 0) run_error("It was not possible to allocate all the individuals to the initial state."); 
	if(cinit_to_use.size() != 0) run_error("It was not possible to allocate all the individuals in the initial population distribution."); 
	
	for(auto f = 0u; f < sp.fix_effect.size(); f++) set_exp_fe(f);
	
	prob_trans_tree = 0;
	
	set_all_obs_trans_value();
}


/// Sets the initial value for cpop
void StateSpecies::set_init_cpop()
{
	auto C = sp.comp_gl.size();
	for(auto c = 0u; c < C; c++){
		cpop[c] = double(init_cond_val.cnum[c]);
	}
}

			

/// Adds an individual through a source transition
void StateSpecies::add_ind_source(unsigned int i, const vector <SourceSamp> &source_samp)
{
	const auto &ind = sp.individual[i];
	auto trange = source_time_range(ind);
	
	if(source_samp.size() == 0) emsg("Cannot sample from source sampler");
	
	auto sum = source_samp[source_samp.size()-1].prob_sum;
	
	auto z = ran()*sum;
	auto j = 0u; 
	while(j < source_samp.size() && z > source_samp[j].prob_sum) j++;
	if(j == source_samp.size()) emsg("Could not simulate source");
	
	SimTrigEvent trig; 
	trig.type = SOURCE_SIM_EV;
	trig.i = i; trig.tdiv = trange.tdivmin+ran()*(trange.tdivmax-trange.tdivmin); trig.c = UNSET; 
	trig.trg = source_samp[j].tr_gl;
	insert_trigger_event(trig);
}
	

/// Gets the potential time range to add an individual through a source
TRange StateSpecies::source_time_range(const IndData &ind) const
{
	const auto &obs = ind.obs;
	double tmin = 0, tmax = model.details.T;
	
	auto j = 0u;
	while(j < obs.size() && obs[j].not_alive == true) j++;
	
	if(j < obs.size()){
		auto t = obs[j].tdiv;
		if(t < tmax) tmax = t;
		if(j > 0){
			auto tmi = obs[j-1].tdiv;
			if(tmi > tmin) tmin = tmi;
			if(t < tmax) tmax = t;
		}
	}
	
	TRange tr; tr.tdivmin = tmin; tr.tdivmax = tmax;
	
	return tr;
}


/// Warning message when loading posterior sample
void StateSpecies::error_load_sample(unsigned int num) const
{
	emsg("Problem loading sample "+to_string(num));
}


/// Extracts any infection information
IndInfFrom StateSpecies::extract_infection_info(string &st) const 
{
	IndInfFrom iif;
	
	if(st.substr(st.length()-1,1) == "]"){
		auto spl = split(st,'[');
		if(spl.size() != 2) error_load_sample(18);
		st = spl[0];
		auto te = spl[1].substr(0,spl[1].size()-1);
		if(te == "ENT_INF") iif.p = ENTER_INF;
		else{
			if(te == "OUT_INF"){ iif.p = OUTSIDE_INF; iif.w = 1;}
			else{
				iif.p = FIND_IIF;
				iif.i = number(te); // Note, this number is converted to the actual individual in set_ind_inf_from() 
				if(iif.i == UNSET) emsg("Should be number");
			}
		}
	}
	
	return iif;
}

			
/// Initialises based on a posterior sample
void StateSpecies::simulate_sample_init(unsigned int ti_end, const SampleSpecies &samp_sp, const vector <string> &ind_key)
{
	double t_end = ti_end;
	
	string warn = "Problem loading posterior sample";
			
	switch(sp.type){
	case INDIVIDUAL:
		{
			Hash hash_compgl;
			for(auto c = 0u; c < sp.comp_gl.size(); c++){
				hash_compgl.add(c,sp.comp_gl[c].name);
			}
			
			Hash hash_tra;
			vector <TransRef> trans_ref;
			for(auto cl = 0u; cl < sp.ncla; cl++){
				const auto &claa = sp.cla[cl];
				for(auto tr = 0u; tr < claa.ntra; tr++){
					TransRef tref; tref.cl = cl; tref.tr = tr;
					hash_tra.add(trans_ref.size(),claa.tra[tr].name);
					trans_ref.push_back(tref);
				}
			}
		
			Hash hash_ind; 
			for(auto i = 0u; i < sp.nindividual_obs; i++){
				const auto &ind = sp.individual[i];
				
				auto ii = add_individual(OBSERVED_IND,ind.name);
				hash_ind.add(ii,ind.name);
			}
			
			const auto &ind_tab = samp_sp.ind_tab;
			
			/*
			// Checks individual effects are correct
			if(ind_tab.ncol-3 != sp.ind_effect.size()){
				error_load_sample(1);
			}
			
			for(auto e = 0u; e < sp.ind_effect.size(); e++){
				if(ind_tab.heading[e+2] != sp.ind_effect[e].name){
					error_load_sample(2);
				}
			}
			*/
			
			for(auto r = 0u; r < ind_tab.nrow; r++){
				const auto &row = ind_tab.ele[r];
				
				auto n = number(row[0]);
				if(n == UNSET) emsg("Cannot find ind_key");
				
				auto name = ind_key[n];
				
				unsigned int i;
				if(name == sp.name+"-"+unobserved_str){
					i = add_individual(UNOBSERVED_IND,"");
				}
				else{
					auto hash_vec = hash_compgl.get_vec_string(name);
					i = hash_ind.existing(hash_vec);
					if(i == UNSET){
						i = add_individual(OBSERVED_IND,name);
						hash_ind.add(i,hash_vec);
					}			
				}					
			
				//auto &ind = individual[i];
				
				auto source = false;
				if(row[1] == "yes") source = true;
				
				auto ev_text = row[row.size()-1];
				if(ev_text != "unobserved"){
					auto col = split(ev_text,' ');		
				
					auto c = UNSET;
					for(auto e = 0u; e < col.size(); e++){
						auto tspl = split(col[e],':');
						
						if(tspl.size() != 2) error_load_sample(3);
						auto t = number(tspl[1]); if(t == UNSET) error_load_sample(4);
						
						t = calc_tdiv(t,model.details);
						
						if(t <= t_end){
							if(c == UNSET && source == false){
								auto co = tspl[0];
										
								auto inf_from = extract_infection_info(co);
			
								c = hash_compgl.find(co);
								if(c == UNSET){
									error_load_sample(5);
								}
							
								add_event(ENTER_EV,i,UNSET,UNSET,UNSET,c,t,inf_from);
							}
							else{
								auto tr = tspl[0];
								
								if(tr != "-" && !begin_str(tr,"move->")){	
									tr = replace(tr,"->","→");
								
									auto inf_from = extract_infection_info(tr);
						
									auto trr = hash_tra.find(tr);
									if(trr == UNSET){
										error_load_sample(8);
									}
									
									const auto &tref = trans_ref[trr];
									
									auto trg = sp.trg_from_tr[c][tref.cl][tref.tr];
									if(trg == UNSET) error_load_sample(9);
								
									const auto &trgl = sp.tra_gl[trg];
									if(trgl.i != c) error_load_sample(10);
									
									auto ty = M_TRANS_EV;
									if(trgl.nm_trans_ref != UNSET) ty = NM_TRANS_EV;
									c = trgl.f;

									add_event(ty,i,trg,UNSET,UNSET,c,t,inf_from);				
								}
							}
						}
					}
				}		
			}	
		
			// Looks to add any move leave events 
			// Loads observation equations (using in sampling individual initial state
			calculate_obs_eqn(seq_vec(obs_eqn_value.size()));
			
			// TO DO added individuals under PPC

			/// Adds any individuals from the data
			for(auto i = 0u; i < sp.nindividual_obs; i++){
				const auto &ind = sp.individual[i];
				
				//auto added_flag = false;
				
				if(1 == 1 && i < sp.nindividual_in){		
					for(const auto &ev : ind.ev){
						auto t = ev.tdiv;
					
						if(t > t_end){
							SimTrigEvent trig; trig.i = i; trig.tdiv = t;
							
							switch(ev.type){
							case ENTER_EV:
								trig.type = ENTER_SIM_EV;
								//added_flag = true;
								trig.c = ind_sample_init_c(ind); trig.trg = UNSET;
								break;
								
							case LEAVE_EV:
								trig.type = LEAVE_SIM_EV;
								trig.c = UNSET; trig.trg = UNSET;
								break;
							
							case MOVE_EV:
								trig.type = MOVE_SIM_EV;
								trig.c = ev.move_c; trig.trg = ev.cl;
								break;
								
							default: emsg("event type not recog"); break;
							}	
							
							insert_trigger_event(trig);
						}
					}
					
					/*
					/// Adds in event data (used during inference to set up initial state)
					for(auto m = 0u; m < ind.obs.size(); m++){
						const auto &ob = ind.obs[m];
						if(ob.type == OBS_TRANS_EV){
							SimTrigEvent trig; 
							trig.type = DATA_TRANS_SIM_EV;
							trig.i = i; trig.tdiv = ob.tdiv; trig.c = m; trig.trg = UNSET;
							insert_trigger_event(trig);
							
							/// Determines if individual is most likely to enter through an observed source
							if(added_flag == false){
								for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
									if(sp.tra_gl[tr].variety == SOURCE_TRANS){
										auto pr = like_trans_prob_obs(ob.obs_eqn_ref[tr]);
										if(pr != LI_WRONG){ added_flag = true; break;}
									}
								}
							}						
						}
					}
					*/
				}
				else{
					//added_flag = true;
				}
				
				
					
				//auto ii = add_individual(OBSERVED_IND,ind.name);
				//auto hash_vec = hash_ind.get_vec_string(row[0]);
				//hash_tra.add(ii,hash_vec);
				//auto ii = i;
				
				// TO DO
				
				/*
				auto ii = add_individual(OBSERVED_IND,ind.name);
			
				*/
		
				
				/*
				// Directly adds ENTER_EV at start of simulation
				// If individual not added then add at beginning
				if(added_flag == false && individual[ii].ev.size() == 0){
					unsigned int c;
					if(ind.ev.size() > 0 && ind.ev[0].type == ENTER_EV){
						if(ind.ev[0].tdiv < t_end){
							stringstream ss;
							ss << "Cannot add individual '" << ind.name << "' at time " << ind.ev[0].t << " prior to posterior simulation start time " << to_string(t_end) << ".";
							emsg(ss.str());
						}
						
						if(ind.ev[0].t != t_end) emsg("Should be at start");
						c = ind_sample_init_c(ind);
						
						IndInfFrom iif; if(sp.comp_gl[c].infected == true) iif.p = ENTER_INF;
					
						add_event(ENTER_EV,ii,UNSET,UNSET,UNSET,c,0,iif);
					}
				}
				*/
			}
		
			
			for(auto f = 0u; f < sp.fix_effect.size(); f++) set_exp_fe(f);
		
			ie_Amatrix_sampler_init();

			sample_ie_Amatrix();	
			
			auto C = sp.comp_gl.size();
			vector <unsigned int> pop_added(C,0);
			for(const auto &ind : individual){
				if(ind.ev.size() > 0){
					const auto &ev = ind.ev[0];
					if(ev.type == ENTER_EV && ev.tdiv == 0){
						pop_added[ev.c_after]++;
					}
				}
			}

			init_cond_val.cnum = pop_added;	

			fit_obs_trans(t_end);   // Fits any observed transition time to events
		}
		break;
	
	case POPULATION: case DETERMINISTIC:
		{
			const auto &tab = samp_sp.cpop_init_tab;
			auto C = sp.comp_gl.size();
			if(tab.nrow != C) error_load_sample(11);

			for(auto c = 0u; c < C; c++){
				if(tab.ele[c][0] != sp.comp_gl[c].name) error_load_sample(12);
				cpop[c] = number(tab.ele[c][1]); 
			}
			
			init_cond_val.cnum.resize(C);
			for(auto c = 0u; c < C; c++) init_cond_val.cnum[c] = (unsigned int)(cpop[c]);
		}
		
		{
			const auto &tab = samp_sp.trans_num_tab;
		
			for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
				if(tab.ele[tr][0] != sp.tra_gl[tr].name) error_load_sample(15);
				
				auto &tnum = trans_num[tr];
				
				auto spl = split(tab.ele[tr][1],',');
				auto k = 0u;
				while(k < spl.size() && tnum.size() < ti_end){
					auto val = spl[k];
					if(val.substr(0,1) == "Z"){
						auto num = number(val.substr(1));
						if(num == UNSET || num != (unsigned int)(num)) error_load_sample(15);
						for(auto j = 0u; j < num; j++){
							tnum.push_back(0);
							if(tnum.size() == ti_end) break;
						}
					}
					else{
						auto num = number(val);
						tnum.push_back(num);
					}
					k++;
				}
			}
			
			cpop_st.resize(ti_end);
		}
		break;
	}
	
	dpop_clear();
}


/// Clears dpop
void StateSpecies::dpop_clear()
{
	for(auto po : dpop_list) dpop[po] = UNSET;
	dpop_list.clear();
}


/// Sets values for tnum_mean
void StateSpecies::set_tnum_mean(unsigned int ti_end)
{
	auto N = sp.tra_gl.size();
	tnum_mean_st.resize(N);
	
	auto list = seq_vec(ti_end);
	for(auto tr = 0u; tr < N; tr++){
		tnum_mean_st[tr].resize(ti_end);
		auto &tms = tnum_mean_st[tr];
		calculate_tnum_mean_para(tms,list,tr,cpop_st);
	}
}


// Determines if there is a flat distribution in terms of individuals entering different compartments
bool StateSpecies::enter_flat_dist(const IndData &ind) const 
{
	const auto &ent = sp.enter[ind.enter_ref];
	if(sp.comp_gl.size() == 1) return true;
	if(ent.c_set != UNSET) return false;
	
	for(auto cl = 0u; cl < sp.ncla; cl++){
		const auto &ent_cl = ent.cla[cl];
		if(ent_cl.c_set != UNSET) return false;
		else{
			const auto &claa = sp.cla[cl];
			const auto &oer = ent_cl.obs_eqn_ref;
			auto C = claa.ncomp;
			for(auto c = 1u; c < C; c++){
				if(obs_eqn_value[oer[c]] !=  obs_eqn_value[oer[0]]) return false;
			}
		}
	}
	
	return true;
}


/// Samples the initial state for the individual
unsigned int StateSpecies::ind_sample_init_c(const IndData &ind) const
{
	const auto &ent = sp.enter[ind.enter_ref];

	if(ent.c_set != UNSET) return ent.c_set;
	
	auto c_after = 0u;
	for(auto cl = 0u; cl < sp.ncla; cl++){
		const auto &ent_cl = ent.cla[cl];
		if(ent_cl.c_set != UNSET) c_after += sp.comp_mult[cl]*ent_cl.c_set;
		else{
			auto sum = 0.0; 
			vector <double> prob, prob_sum;
			const auto &claa = sp.cla[cl];
			const auto &oer = ent_cl.obs_eqn_ref;
			auto C = claa.ncomp;
			for(auto c = 0u; c < C; c++){
				auto pr = obs_eqn_value[oer[c]];
				sum += pr;
				prob.push_back(pr); prob_sum.push_back(sum);
			}
			
			auto z = ran()*sum;
			auto c = 0u; while(c < C && z > prob_sum[c]) c++;
			if(c == C) emsg("Zero problem");
			
			c_after += sp.comp_mult[cl]*c;
		}
	}
	
	return c_after;
}


/*
/// Gets a new unique name for an individual
string StateSpecies::get_new_ind_name(string pre, unsigned int num) const
{
	auto loop = 0u;
	do{
		string name;
		if(loop == 0) name = pre+"Ind."+tstr(num); 
		else name = pre+"Ind."+tstr(num)+"("+alphabet[loop-1]+")";
		
		auto i = 0u; while(i < individual.size() && individual[i].name != name) i++;
		if(i == individual.size()) return name;
		loop++;
	}while(loop < 27);
	
	emsg("Could not get individual name");
	return "";
}
*/


/// Sets up the exponential of the fixed effects
void StateSpecies::set_exp_fe(unsigned int f)
{	
	const auto &fe = sp.fix_effect[f];
		
	const auto &par = model.param[fe.th];

	double pval;
	if(par.variety == CONST_PARAM){
		pval = par.get_value(0);
	}
	else{
		auto th2 = par.get_param_vec(0);
		if(th2 == UNSET) emsg("Should not be unset1");		
		pval = param_val.value[th2];
	}
	
	auto sum = 0.0;
	auto num = 0u;
	for(auto &ind : individual){
		auto X = ind.X[f];
		if(X != UNSET){
			auto val = exp(X*pval);
			ind.exp_fe[f] = val;
			sum += val;
			num++;
		}
	}
	
	if(sum == 0) emsg("Fixed effect problem");
	
	auto fac = num/sum;

	for(auto &ind : individual){
		auto X = ind.X[f];
		if(X == UNSET) ind.exp_fe[f] = 1;
		else{
			ind.exp_fe[f] *= fac;
		}
	}
}


/*
/// Restores the values for exp_fe
void StateSpecies::set_exp_fe_restore(unsigned int f, const vector <double> &store)
{
	auto j = 0u;
	for(auto &ind : individual){
		ind.exp_fe[f] = store[j]; j++;
	}
}
*/


/// Sets the values for exponentiated individual effects
vector <double> StateSpecies::set_exp_ie(Individual &ind) const
{
	const auto &indeff = sp.ind_effect;
	const auto &iegs = ind_eff_group_sampler;
	
	auto N = indeff.size();
	
	if(ind.ie.size() != N) emsg("Sizes do not agree");
	
	vector <double> store;
	
	ind.exp_ie.resize(N);
	for(auto i = 0u; i < indeff.size(); i++){
		const auto &ie = indeff[i];
		auto var = iegs[ie.index].omega[ie.num][ie.num];
		store.push_back(ind.exp_ie[i]);
		
		ind.exp_ie[i] = exp_clip(ind.ie[i]-0.5*var);
	}
	
	return store;
}


/// Sets ind.ie based in fixed value for ind.exp_ie
void StateSpecies::set_IE_ie(unsigned int i, unsigned int e)
{
	const auto &indd = sp.individual[i];
	auto &ind = individual[i];
	const auto &ie = sp.ind_effect[e];
	auto var = ind_eff_group_sampler[ie.index].omega[ie.num][ie.num];
		
	auto val = indd.set_IE[e]; if(val == UNSET) emsg("Should not be unset");

	ind.ie[e]	= log(val)+0.5*var;
}


/// Recalcualted exp_ie for a given individual effect
void StateSpecies::recalculate_exp_ie(unsigned int ie)
{
	auto &ind_eff = sp.ind_effect[ie];
	
	auto g = ind_eff.index;
	auto j = ind_eff.num;
	const auto &iegs = ind_eff_group_sampler[g];
	
	auto var = iegs.omega[j][j];
		
	for(auto &ind : individual){	
		ind.exp_ie[ie] = exp_clip(ind.ie[ie]-0.5*var);
	}
}


/// Initialises sampler used to sample individual effects
void StateSpecies::ie_sampler_init()
{
	ind_eff_group_sampler.clear();
	ind_eff_group_sampler.resize(sp.ind_eff_group.size());
	
	for(auto i = 0u; i < sp.ind_eff_group.size(); i++){
		const auto &ieg = sp.ind_eff_group[i];
		
		auto &iegs = ind_eff_group_sampler[i];
		auto N = ieg.list.size();
		iegs.omega.resize(N); iegs.omega_Z.resize(N); iegs.omega_inv.resize(N);
		for(auto j = 0u; j < N; j++){
			iegs.omega[j].resize(N); iegs.omega_Z[j].resize(N); iegs.omega_inv[j].resize(N);
		}
		
		calculate_omega(i);
	}
}



/// Initialises sampler for individual effects which use A martrix
void StateSpecies::ie_Amatrix_sampler_init()
{
	for(auto ig = 0u; ig < sp.ind_eff_group.size(); ig++){
		const auto &ieg = sp.ind_eff_group[ig];
		auto &iegs = ind_eff_group_sampler[ig];
		
		const auto &Aieg = ieg.A_matrix;
		if(Aieg.set == true){
			auto I = individual.size();
			vector <unsigned int> map(I);
			for(auto i = 0u; i < I; i++){
				auto name = individual[i].name;
				auto ii = Aieg.hash_ind_list.find(name);
				if(ii == UNSET) alert_input("Cannot find individual '"+name+"' in the A matrix");
				map[i] = ii;
			}
			
			auto &A = iegs.A;
			A.resize(I);
			for(auto j = 0u; j < I; j++){
				A[j].resize(I);
				for(auto i = 0u; i < I; i++){
					A[j][i] = Aieg.value[map[j]][map[i]];
				}
			}
			
			auto illegal = false;
			iegs.A_Z = calculate_cholesky(A,illegal);
		
			if(illegal) alert_input("Cholesky decomposition of A matrix not possible. This means that the matrix A is not positive-definite, and it is not possible model individual effects using a multivariate-normal distribution. This can happen when using the genomic relationship matrix (GRM) for A. Techniques like blending the GRM with a pedigree-based matrix or using a weighted GRM can help resolve this issue.");
			
			auto A_inv = invert_matrix(A);
			tidy(A_inv);
			//print_matrix("Ainv final",A_inv);
					
			iegs.A_inv = A_inv;
			iegs.A_inv_diag.resize(I);
			iegs.A_inv_nonzero.resize(I);
			for(auto j = 0u; j < I; j++){
				iegs.A_inv_diag[j] = A_inv[j][j];
				for(auto i = 0u; i < I; i++){
					if(A_inv[j][i] != 0){
						NZElement nze; nze.i = i; nze.value = A_inv[j][i];
						iegs.A_inv_nonzero[j].push_back(nze);
					}
				}
			}				
		}
	}
}
			

/// Calculates the omega matrix for individual effect
void StateSpecies::calculate_omega(unsigned int g)
{
	auto &iegs = ind_eff_group_sampler[g];

	iegs.omega = sp.calculate_omega_basic(g,param_val,model.param);
	
	auto illegal = false;
	iegs.omega_Z = calculate_cholesky(iegs.omega,illegal);
	if(illegal) emsg_input("Cholesky should not be illegal");
	
	iegs.omega_inv = invert_matrix(iegs.omega);
}


/*
/// Restore the values in omega
void StateSpecies::calculate_omega_restore(unsigned int g, const vector <double> &store) 
{
	auto &iegs = ind_eff_group_sampler[g];
	const auto &ieg = sp.ind_eff_group[g];
	auto N = ieg.list.size();
	
	auto k = 0u;
	for(auto j = 0u; j < N; j++){
		for(auto i = 0u; i < N; i++){
			iegs.omega[j][i] = store[k]; k++;
			iegs.omega_Z[j][i] = store[k]; k++;
			iegs.omega_inv[j][i] = store[k]; k++;
		}
	}
}
*/


/// Samples the individual effects 
vector <double> StateSpecies::sample_ie() const
{
	auto N = sp.ind_effect.size();               // The number of individual effects
	
	vector <double> vec(N,UNSET);
	
	auto flag = false;
	for(auto i = 0u; i < sp.ind_eff_group.size(); i++){
		const auto &ieg = sp.ind_eff_group[i];
		
		const auto &iegs = ind_eff_group_sampler[i];
		
		if(ieg.A_matrix.set == false){
			auto samp = sample_mvn(iegs.omega_Z);
		
			if(samp.size() != ieg.list.size()) emsg("Wrong size2");
			
			for(auto j = 0u; j < ieg.list.size(); j++){
				auto k = ieg.list[j].index;
				if(k >= N) emsg("Out of range5");
				if(vec[k] != UNSET) emsg("Should not be set");
				vec[k] = samp[j];
			}
		}
		else flag = true;
	}
	
	if(flag == false){
		for(auto i = 0u; i < N; i++){
			if(vec[i] == UNSET) emsg("Should not be unset3");
		}
	}
	
	return vec;
}


/// Samples the individual effects with A matrix
void StateSpecies::sample_ie_Amatrix()
{
	string warn;
	for(auto i = 0u; i < sp.ind_eff_group.size(); i++){
		const auto &ieg = sp.ind_eff_group[i];
		
		const auto &iegs = ind_eff_group_sampler[i];

		if(ieg.A_matrix.set == true){
			auto N = ieg.list.size();
			auto I = individual.size();
				
			if(mode == PPC && ieg.ppc_resample == false){
				// This is dealt with in set_ie_from_samp
			}
			else{
				auto M = N*I;
				
				vector <double> vec(M);
				for(auto i = 0u; i < M; i++) vec[i] = normal_sample(0,1,warn);
				
				for(auto j = 0u; j < M; j++){
					auto j_A = (unsigned int)(j/N);
					auto j_O = j%N;
					
					auto sum = 0.0;
					for(auto i = 0u; i < M; i++){
						auto i_A = (unsigned int)(i/N);
						auto i_O = i%N;
					
						sum += iegs.A_Z[j_A][i_A]*iegs.omega_Z[j_O][i_O]*vec[i];
					}
					
					individual[j_A].ie[ieg.list[j_O].index] = sum;
				}			
			}				
		}
	}
}


/// Returns the individual-based factor which acts on Markov equation
double StateSpecies::get_indfac(const Individual &ind, const MarkovEqn &mar_eqn) const
{
	auto val = 1.0;
	for(auto ie : mar_eqn.ind_eff_mult) val *= ind.exp_ie[ie];
	for(auto fe : mar_eqn.fix_eff_mult) val *= ind.exp_fe[fe];
	
	if(!mar_eqn.rate) val = 1.0/val;
		
	if(false){
		cout << ind.name << "   ";
		cout << eqn[mar_eqn.eqn_ref].te << " ";
		for(auto ie : mar_eqn.ind_eff_mult) cout << "mult IE " << ie << endl;
		for(auto fe : mar_eqn.fix_eff_mult) cout << "mult FE " << fe << endl;
		cout << val << "val" << endl;
	}
	
	return val;
}


/// Updates population-based species
void StateSpecies::update_population_based(unsigned int ti, bool stoc)
{		
	auto N = sp.tra_gl.size();
	vector <double> tnum_mean(N);
	for(auto i = 0u; i < N; i++){
		tnum_mean[i] = calculate_tnum_mean(ti,i,cpop);
	}
	
	if(false){
		for(auto val : cpop) cout << val << ","; 
		cout << "cpop" << endl;
		
		for(auto val : param_val.value) cout << val << ","; 
		cout << "paramval" << endl;
		
		//for(auto val : popnum) cout << val << ","; 
		//cout << "popnum" << endl;
		
		for(auto val : tnum_mean) cout << val << ","; 
		cout << " val" << endl;
		for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
			cout << sp.tra_gl[tr].name << " " << tnum_mean[tr] << endl;
		}
		emsg("tnum_mean");
	}
	
	auto tnum = sample_trans_num(tnum_mean,stoc);
	
	for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
		tnum_mean_st[tr].push_back(tnum_mean[tr]);
		trans_num[tr].push_back(tnum[tr]);
	}
	
	cpop_st.push_back(cpop);
	
	update_cpop(ti,cpop,tnum,false);
}


/// Updates population-based species
void StateSpecies::regenerate_t(unsigned int ti, bool include_derive)
{		
	switch(type){
	case INDIVIDUAL:
		for(const auto &ecd : event_change_div[ti]){
			auto i = ecd.i;
			auto c = ecd.c_before;
			if(c != UNSET) update_dpop_ind(c,-1,i,include_derive);
			
			c = ecd.c_after;
			if(c != UNSET) update_dpop_ind(c,1,i,include_derive);
		}
		break;
				
	case POPULATION: case DETERMINISTIC:
		{	
			auto N = trans_num.size();
			vector <double> tnum(N);
			cpop_st[ti] = cpop;
			for(auto tr = 0u; tr < N; tr++) tnum[tr] = trans_num[tr][ti];
			
			update_cpop(ti,cpop,tnum,include_derive);
		}
		break;
	}
}


/// Updates the compartmental populations based on transition numbers
void StateSpecies::update_cpop(unsigned int ti, vector <double> &cpop, const vector <double> &tnum, bool include_derive)
{
	for(auto i = 0u; i < sp.tra_gl.size(); i++){
		const auto &tra = sp.tra_gl[i];
		auto num = tnum[i];
	
		if(num != 0){
			{
				auto c = tra.i;
				if(c != UNSET){ cpop[c] -= num; update_dpop(c,-num,include_derive);}
			}
			{
				auto c = tra.f;
				if(c != UNSET){ cpop[c] += num; update_dpop(c,num,include_derive);}
			}
		}
	}
	
	if(sp.add_rem_pop_on){
		for(auto c : sp.add_rem_pop_change[ti]){
			auto num = sp.add_rem_pop[ti][c];
			cpop[c] += num; update_dpop(c,num,include_derive);
		}
	}
}


/// Updates dpop
void StateSpecies::update_dpop(unsigned int c, double num, bool include_derive)
{
	for(const auto po : sp.comp_gl[c].pop_ref_simp){
		if(dpop[po] == UNSET){
			dpop[po] = num;
			dpop_list.push_back(po);
		}
		else{
			dpop[po] += num;
		}
	}

	if(include_derive){
		for(const auto &pr : sp.comp_gl[c].pop_ref_derive){
			auto po = pr.po;
			if(dpop[po] == UNSET){
				dpop[po] = num;
				dpop_list.push_back(po);
			}
			else{
				dpop[po] += num;
			}
		}
	}
}


/// Updates dpop for an individual-based model
void StateSpecies::update_dpop_ind(unsigned int c, double val, unsigned int i, bool include_derive)
{
	const auto &prs = sp.comp_gl[c].pop_ref_simp;
	if(prs.size() == 0 && !include_derive) return;
	
	const auto &ind = individual[i];
	for(const auto po : prs){
		const auto &pop = model.pop[po];
		auto num = val;
		for(auto ie : pop.ind_eff_mult) num *= ind.exp_ie[ie];
		for(auto fe : pop.fix_eff_mult) num *= ind.exp_fe[fe];
		
		if(dpop[po] == UNSET){
			dpop[po] = num;
			dpop_list.push_back(po);
		}
		else{
			dpop[po] += num;
		}
	}
	
	if(include_derive){
		for(const auto &pr : sp.comp_gl[c].pop_ref_derive){
			auto po = pr.po;
			const auto &pop = model.pop[po];
			auto num = val;
			for(auto ie : pop.ind_eff_mult) num *= ind.exp_ie[ie];
			for(auto fe : pop.fix_eff_mult) num *= ind.exp_fe[fe];
			
			if(dpop[po] == UNSET){
				dpop[po] = num;
				dpop_list.push_back(po);
			}
			else{
				dpop[po] += num;
			}
		}
	}
}


/// Samples transition number given transition rates
vector <double> StateSpecies::sample_trans_num(const vector <double> &tnum_mean, bool stochastic) const
{
	auto N = tnum_mean.size();
	vector <double> tnum(N);
	
	string warn;
	for(auto tr = 0u; tr < N; tr++){
		if(stochastic == true){
			auto val = poisson_sample(tnum_mean[tr],warn);	
			if(val == UNSET) sp.sampling_error(tr,warn);
			tnum[tr] = val;
		}
		else tnum[tr] = tnum_mean[tr];
	}
	
	return tnum;
}


/// Calculates the rate for different transitions
double StateSpecies::calculate_tnum_mean(unsigned int ti, unsigned int i, const vector <double> &cpop) const
{
	const auto &tr = sp.tra_gl[i];
	if(tr.ev_type != M_TRANS_EV) emsg("Should be exponential");
	
	const auto &mev = markov_eqn_vari[tr.markov_eqn_ref];
	double ra;
	if(mev.time_vari) ra = mev.value_t[ti];
	else ra = mev.value_t[0];

	auto ci = tr.i;
	double pop;
	
	if(ci == UNSET) pop = 1.0;
	else{ pop = cpop[ci]; if(pop < 0) pop = 0;}
	
	return pop*ra;
}


/// Calculates the rate for different transitions for a series of time points (determined by list)
void StateSpecies::calculate_tnum_mean_para(vector <double> &tnum_mean, vector <unsigned int> list, unsigned int i, const vector < vector <double> > &cpop_t) const
{
	const auto &tr = sp.tra_gl[i];
	if(tr.ev_type != M_TRANS_EV) emsg("Should be exponential");
	
	const auto &mev = markov_eqn_vari[tr.markov_eqn_ref];
	const auto &val_t = mev.value_t;
	auto time_vari = mev.time_vari;
	
	auto ci = tr.i;
	
	auto K = list.size();
	if(ci == UNSET){ 
		for(auto k = 0u; k < K; k++){
			auto ti = list[k];
			if(time_vari) tnum_mean[ti] = val_t[ti];
			else tnum_mean[ti] = val_t[0];
		}
	}
	else{
		for(auto k = 0u; k < K; k++){
			auto ti = list[k];
			
			auto pop = cpop_t[ti][ci];
			if(pop <= 0) tnum_mean[ti] = 0;
			else{
				if(time_vari) tnum_mean[ti] = val_t[ti]*pop;
				else tnum_mean[ti] = val_t[0]*pop;
			}
		}
	}		
}


/// Generates an A matrix (for testing)
void StateSpecies::generate_A()
{
	ofstream fout("Testing/M.csv");
	for(auto i = 0u; i < individual.size(); i++){
		if(i != 0) fout << ",";
		fout << "\"" << individual[i].name << "\""; 
	}		
	fout << endl;
	
	for(auto j = 0u; j < individual.size(); j++){
		for(auto i = 0u; i < individual.size(); i++){
			if(i != 0) fout << ",";
			if(i == j) fout << 1;
			else{
				if((unsigned int)(i/10) == (unsigned int)(j/10)) fout << 0.5;
				else fout << 0;
			}
		}
		fout << endl;
	}
}


void StateSpecies::check_precalc_num(unsigned long long n)
{
	const auto &precalc = param_val.precalc;
	if(precalc.size() != n) emsg("problem");
}


/// Performs a MBP
void StateSpecies::mbp(double sim_prob, vector < vector <double> > &popnum_t, vector < vector <double> > &popcomb_t, const vector <double> &popcombw_value)
{			
	cpop_st_f.clear();
	
	auto C = sp.comp_gl.size();
	vector <double> cpop(C);
	for(auto c = 0u; c < C; c++) cpop[c] = double(init_cond_val.cnum[c]);	
		
	auto N = sp.tra_gl.size();

	string warn;
	
	vector <int> num(N);
	for(auto ti = 0u; ti < T; ti++){
		cpop_st_f.push_back(cpop);
		
		update_quantities_mbp(ti,popnum_t,popcomb_t,popcombw_value);
		
		for(auto tr = 0u; tr < N; tr++){
			auto tnum_mean_i = tnum_mean_st[tr][ti];
			auto tnum_mean_f = calculate_tnum_mean(ti,tr,cpop);
			tnum_mean_st_f[tr][ti] = tnum_mean_f;
			
			auto num_i = trans_num[tr][ti];

			unsigned int num_f;	
			if(sim_prob == 0 || ran() > sim_prob){  // Does a MBP
				if(tnum_mean_f > tnum_mean_i){
					auto val = poisson_sample(tnum_mean_f-tnum_mean_i,warn);
					
					if(val == UNSET) sp.sampling_error(tr,warn);
					num_f = num_i + val;
				}
				else{
					if(tnum_mean_i == tnum_mean_f) num_f = num_i;
					else{
						num_f = binomial_sample(tnum_mean_f/tnum_mean_i,num_i,warn);
						
						if(num_f == UNSET) sp.sampling_error(tr,warn);
					}
				}
			}
			else{                                   // Does a simulation	
				num_f = poisson_sample(tnum_mean_f,warn);	
				if(num_f == UNSET) sp.sampling_error(tr,warn);
			}
		
			num[tr] = num_f;
			tnum_mean_st_f[tr][ti] = tnum_mean_f; 
			trans_num_f[tr][ti] = num_f;
		}
		
		/// Updates cpop
		if(ti+1 < T){
			for(auto tr = 0u; tr < N; tr++){
				auto n = num[tr];
				if(n != 0){
					const auto &tra = sp.tra_gl[tr];
					auto ci = tra.i;
					if(ci != UNSET){ cpop[ci] -= n; update_dpop(ci,-n,false);}
					
					auto cf = tra.f;
					if(cf != UNSET){ cpop[cf] += n; update_dpop(cf,n,false);}
				}
			}
			
			if(sp.add_rem_pop_on){
				for(auto c : sp.add_rem_pop_change[ti]){
					auto val = sp.add_rem_pop[ti][c];
					cpop[c] += val; update_dpop(c,val,false);
				}
			}
		}
	}
	
	dpop_clear();
	
	trans_num = trans_num_f;
	tnum_mean_st = tnum_mean_st_f;
	
	cpop_st = cpop_st_f;
}


/// Updates popnum_t, popcomb_t, markov equation values and time-varying precalc
void StateSpecies::update_quantities_mbp(unsigned int ti, vector < vector <double> > &popnum_t, vector < vector <double> > &popcomb_t, const vector <double> &popcombw_value)
{
	markov_update = sp.markov_update_t[ti];
	auto p = sp.p_species;
	
	// Sets markov equation values
	
	if(ti > 0){
		popnum_t[ti] = popnum_t[ti-1];
		popcomb_t[ti] = popcomb_t[ti-1];
			
		auto &pop = popnum_t[ti];
		auto &popcomb = popcomb_t[ti];
		
		const auto &mpop = model.pop;
			
		for(auto po : dpop_list){
			auto p1 = pop[po];
			pop[po] += dpop[po];
			dpop[po] = UNSET;
			auto p2 = pop[po];
		
			for(const auto &mer : mpop[po].markov_eqn_ref){
				if(mer.p == p){
					for(auto e : mer.list) markov_update[e] = FULL_ME_UPDATE;
				}
			}
			
			if(p1 < 0) p1 = 0;
			if(p2 < 0) p2 = 0;
			auto dp = p2-p1;
			
			for(const auto &pcr : model.pop[po].popcomb_ref){
				popcomb[pcr.pcref] += dp*popcombw_value[pcr.wref];
			}
		}
		
		dpop_list.clear();
	}
	
	// Initialises any precalc values that depend on time
	model.param_spec_precalc_time(ti,popcomb_t,param_val,false);
	
	update_markov_value(ti,popcomb_t[ti]);
}


/// Accepts a MBP
void StateSpecies::mbp_accept(double &like_ch)
{
	like_ch -= sum(Li_markov_pop);
	for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
		auto &Li = Li_markov_pop[tr];
		auto &tn = trans_num[tr];
		auto &tnm = tnum_mean_st[tr];
		for(auto ti = 0u; ti < T; ti++){
			Li[ti] = poisson_probability(tn[ti],tnm[ti]);
		}
	}
	like_ch += sum(Li_markov_pop);
}


/// Moves a single event to a new time and generates the new event sequence
unsigned int StateSpecies::move_event(vector <Event> &ev, unsigned int index, double t_new) const 
{
	auto flag = false;
	auto ev_store = ev[index];
	auto E = ev.size();
	auto t = ev_store.tdiv;
	
	if(t_new > t){
		while(index+1 < E && ev[index+1].tdiv < t_new){
			ev[index] = ev[index+1];
			index++;
			flag = true;
		}							
	}
	else{
		while(index > 0 && ev[index-1].tdiv > t_new){
			ev[index] = ev[index-1];
			index--;
			flag = true;
		}			
	}
	
	auto tr_gl_new = UNSET;

	// If the move event crosses an event in another classification
	if(flag == true){  
		ev[index] = ev_store;
		ev[index].tdiv = t_new;
		
		ensure_consistent(ev);
		tr_gl_new = ev[index].tr_gl;
	}
	else{
		ev[index].tdiv = t_new;
	}

	return tr_gl_new;
}


/// Used to order events
bool Event_ord (const Event &ev1, const Event &ev2)                      
{ return (ev1.tdiv < ev2.tdiv); };  


/// Makes sure event sequence
void StateSpecies::make_consistent(vector <Event> &event) const
{
	if(sp.multi_trans_cl){	
		// Sorts events by time 
		sort(event.begin(),event.end(),Event_ord);    
		
		auto c = UNSET;
		for(auto k = 0u; k < event.size(); k++){	
			auto &ev = event[k];
			if(sp.correct_ev(c,ev) == true) emsg("Inconsistent");
			c = ev.c_after; 
		}
	}
	
	set_m_ti_origin(event);
}


/// Sets cpop_st for population-based models (based on initial condition and trans_num)
void StateSpecies::set_cpop_st()
{	
	switch(sp.type){
	case POPULATION: case DETERMINISTIC: break;
	default: emsg("cpop_st only defined for population-based model"); break;
	}

	auto C = sp.comp_gl.size();
	vector <double> cpop(C);
	
	switch(sp.init_cond.type){
	case INIT_POP_FIXED: case INIT_POP_DIST:	
		for(auto c = 0u; c < C; c++) cpop[c] = double(init_cond_val.cnum[c]);
		break;
		
	case INIT_POP_NONE:
		for(auto c = 0u; c < C; c++) cpop[c] = 0;
		break;
	}
	
	auto N = sp.tra_gl.size();
			
	cpop_st.resize(T);
	for(auto ti = 0u; ti < T; ti++){
		auto C = sp.comp_gl.size();
			
		for(auto c = 0u; c < C; c++) cpop_st[ti] = cpop;
		
		for(auto tr = 0u; tr < N; tr++){
			auto n = trans_num[tr][ti];
		
			if(n != 0){
				const auto &tra = sp.tra_gl[tr];
				auto ci = tra.i;
				if(ci != UNSET) cpop[ci] -= n;
				
				auto cf = tra.f;
				if(cf != UNSET) cpop[cf] += n;
			}
		}
		
		if(sp.add_rem_pop_on){
			for(auto c : sp.add_rem_pop_change[ti]){
				cpop[c] += sp.add_rem_pop[ti][c];
			}
		}
	}
}


/// Calculates cpop for individual-based model (used for rep num)
vector < vector <double> > StateSpecies::ibm_cpop_st() const
{	
	auto C = sp.comp_gl.size();
	
	vector < vector <double> > cpop_st;
	cpop_st.resize(T);
	for(auto ti = 0u; ti < T; ti++) cpop_st[ti].resize(C,0);
	
	for(const auto &ind : individual){
		auto c = UNSET;
		auto ti = 0u;
		for(auto e = 0u; e <= ind.ev.size(); e++){
			double t;
			if(e < ind.ev.size()) t = ind.ev[e].tdiv;
			else t = T;
						
			while(ti < t){
				if(c != UNSET) cpop_st[ti][c]++;
				ti++;
			}
			
			if(e < ind.ev.size()) c = ind.ev[e].c_after;
		}
	}
	
	return cpop_st;
}


/// Gets the observation probability on an observation for a transition
double StateSpecies::get_trans_obs_prob(unsigned int trg, const ObsData &ob) const
{
	if(ob.time_vari) return obs_eqn_value[ob.obs_eqn_ref[trg]];
	else return obs_eqn_value[sp.obs_trans[ob.ref].obs_eqn_ref[trg]];
}


/// Gets the observation probability on an observation for a compartment
double StateSpecies::get_comp_obs_prob(unsigned int c, const ObsData &ob) const
{
	auto c_exact = ob.c_exact; 
	if(c_exact != UNSET){
		if(c == c_exact) return 1;
		return 0;
	}

	return obs_eqn_value[ob.obs_eqn_ref[c]];
}


/// Compares a covariance matrix with one from individual effects
void StateSpecies::compare_covar(string te, const vector < vector <double> > &omega, unsigned int g) const
{
	const auto &ieg = sp.ind_eff_group[g];
	
	auto N = ieg.list.size();
	vector <double> av;
	vector < vector <double> > av2;
	av.resize(N); av2.resize(N);
	for(auto j = 0u; j < N; j++){	
		av2[j].resize(N,0);
	}
	
	for(const auto &ind : individual){
		for(auto i = 0u; i < N; i++){
			av[i] += ind.ie[ieg.list[i].index];
			for(auto j = 0u; j < N; j++){
				av2[i][j] += ind.ie[ieg.list[i].index]*ind.ie[ieg.list[j].index];
			}
		}
	}
	
	auto I = individual.size();
	
	vector < vector <double> > M;
	M.resize(N);
	for(auto j = 0u; j < N; j++){
		M[j].resize(N);
		for(auto i = 0u; i < N; i++){
			M[j][i] = av2[j][i]/I - (av[j]/I)*(av[i]/I);
		}
	}
	
	cout << te << endl;
	print_matrix("omega",omega);
	print_matrix("omega ind",M);
}


/// Gets a list of linked events
ListMove StateSpecies::get_ev_link_listmove(unsigned int e, const vector <Event> &event,  const Individual &ind, const vector < vector <double> > &popcomb_t) const
{
	ListMove lm;

	auto E = event.size();
	
	// Keeps a map which stores all event moves considered so far
	auto &move = lm.move;
	move.resize(E,false);

	const auto &ev_ro = event[e];
	if(ev_ro.observed == true) return lm;

	if(ev_ro.type != NM_TRANS_EV && ev_ro.type != M_TRANS_EV) return lm;
		
	// Makes sure that first event is not linked to something earlier	
	if(ev_ro.type == NM_TRANS_EV){
		auto ee = ev_ro.e_origin;
		if(ev_link(ev_ro,ind,popcomb_t)){
			if(!event[ee].observed) return lm;
			else{
				if(sp.tra_gl[ev_ro.tr_gl].type == PERIOD) return lm;
			}
		}
	}
	
	// Works out which transitions come after
	vector < vector <unsigned int> > after;
	after.resize(E);
	
	for(auto ee = 0u; ee < E; ee++){
		const auto &ev = event[ee];
		if(ev.observed == false && ev.type == NM_TRANS_EV){
			after[ev.e_origin].push_back(ee);
		}
	}
	
	// Makes a list of all events which are being moved
	auto &list = lm.list;

	list.push_back(e); move[e] = true;

	// Expands the number of events which are simultaneously moved
	auto i = 0u; 
	while(i < list.size()){
		auto ee = list[i];
		for(auto eee : after[ee]){
			if(!move[eee] && !event[eee].observed && ev_link(event[eee],ind,popcomb_t)){
				list.push_back(eee);
				move[eee] = true;
			}
		}
		i++;
	}
	
	return lm;
}


/// Works out the time range over which the multi-event proposals can be moved 
TRange StateSpecies::ev_link_trange(const ListMove &lm, const vector <Event> &event) const 
{
	auto ncla = sp.ncla;
	auto E = event.size();
	double t_start = 0, t_end = T;

	const auto &move = lm.move;
	
	// Works out the size of any potential change which is valid
	vector <double> time(ncla,t_start);
	vector <unsigned int> e_st(ncla,UNSET);
	
	double dtmin = -LARGE, dtmax = LARGE;
	for(auto e = 0u; e < E; e++){
		const auto &ev = event[e];
		auto t = ev.tdiv;
		
		if(ev.c_after == UNSET){
			for(auto cl = 0u; cl < ncla; cl++){
				auto ee = e_st[cl];
				if(ee != UNSET && move[ee]){
					auto dtt = t-time[cl];
					if(dtt < dtmax) dtmax = dtt;
				}
			}
		}
		else{
			switch(ev.type){ 
			case ENTER_EV:
				for(auto cl = 0u; cl < ncla; cl++){
					time[cl] = t;
					e_st[cl] = e;
				}
				break;
				
			case LEAVE_EV:
				emsg("Should be dealt with");
				break;
				
			case MOVE_EV: case NM_TRANS_EV: case M_TRANS_EV: 
				{
					auto cl = ev.cl;
					auto ee = e_st[cl];
					
					if(move[e] && !(ee != UNSET && move[ee])){
						auto dtt = time[cl]-t;
						if(dtt > dtmin) dtmin = dtt;
					}
					
					if(!move[e] && (ee != UNSET && move[ee])){
						auto dtt = t-time[cl];
						if(dtt < dtmax) dtmax = dtt;
					}
				
					if(move[e]){
						auto dtt = t_end-t;
						if(dtt < dtmax) dtmax = dtt;
					}
					
					time[cl] = ev.tdiv;
					e_st[cl] = e;
				}
				break;
			}	
		}
	}
	
	TRange trange; trange.tdivmin = dtmin; trange.tdivmax = dtmax;
	return trange;	
}


/// Determines if two events are linked, either because of period or a small CV
bool StateSpecies::ev_link(const Event &ev, const Individual &ind, const vector < vector <double> > &popcomb_t) const 
{
	const auto &tra = sp.tra_gl[ev.tr_gl];
	auto m = tra.nm_trans_ref;
	const auto &nmt = sp.nm_trans[m];
	const auto &ref = nmt.dist_param_eq_ref;
	const auto &precalc = param_val.precalc;
	auto ti = ev.ti;

	switch(tra.type){
	case EXP_RATE: case EXP_MEAN: emsg("Should not be"); return false;
	case EXP_RATE_NM: case EXP_MEAN_NM: return false;
	case GAMMA: case LOG_NORMAL:
		{
			auto cv = eqn[ref[1]].calculate_indfac(ind,ti,popcomb_t[ti],precalc);
			if(cv < LINK_CV_THRESH) return true;
		}
		return false;
	
	case ERLANG:
		{
			auto shape = eqn[ref[1]].calculate_indfac(ind,ti,popcomb_t[ti],precalc);
			if(1.0/sqrt(shape) < LINK_CV_THRESH) return true;
			return true;
		}
		return false;
		
	case WEIBULL: 
		{
			auto shape = eqn[ref[1]].calculate_indfac(ind,ti,popcomb_t[ti],precalc);
			if(shape > LINK_WEIBULL_SHAPE) return true;
		}
		return false;
		
	case PERIOD: return true;
	}
	
	return true;
}



/// Determines if individual is started by a source
bool StateSpecies::source_ind(unsigned int i) const 
{
	const auto &ind = individual[i];
	if(ind.ev.size() > 0){
		if(ind.ev[0].type == M_TRANS_EV) return true;
	}
	return false;
}


/// Works out how many source individual 
unsigned int StateSpecies::source_num(unsigned int min, unsigned int max) const
{
	auto num = 0u;
	for(auto i = min; i < max; i++){
		if(source_ind(i)) num++;
	}	
	return num;
}


/// Establishes regions when individuals are infected
vector < vector <InfPeriod> >  StateSpecies::get_inf_period(const vector <unsigned int> &ref) const
{	
	vector < vector <InfPeriod> > inf_period;
	inf_period.resize(individual.size());
	for(auto i = 0u; i < individual.size(); i++){
		auto infe = false;
		double inf_start = UNSET;
		for(const auto &ev : individual[i].ev){
			auto caf = ev.c_after;
			if(infe){
				if(caf == UNSET || ref[caf] == UNSET){
					auto ti = get_ti(ev.tdiv);
					double end_inf = ti+1; 
				
					InfPeriod inf_per; 
					inf_per.start = inf_start;
					inf_per.end = ev.tdiv;
					inf_per.end_inf = end_inf;
					inf_per.num_inf = 0;
					inf_period[i].push_back(inf_per);
					inf_start = UNSET;
					infe = false;
				}
			}
			else{
				if(caf != UNSET && ref[caf] != UNSET){
					inf_start = ev.tdiv;
					infe = true;
				}
			}	
		}
		
		if(inf_start != UNSET){
			InfPeriod inf_per; 
			inf_per.start = inf_start;
			inf_per.end = T;
			inf_per.num_inf = 0;;
			inf_period[i].push_back(inf_per);
		}
	}
	
	if(false){
		for(auto i = 0u; i < individual.size(); i++){
			cout << individual[i].name << ": ";
			for(auto ip : inf_period[i]){
				cout << ip.start << " - " << ip.end << "   "; 
			}
			cout << endl;
		}
		emsg("rr");
	}
	
	return inf_period;
}


/// Stores tnum_mean_st such that back back be used
void StateSpecies::tnum_mean_st_back(unsigned int tr, unsigned int ti1, unsigned int ti2)
{
	const auto &Li = Li_markov_pop[tr];
	const auto &tnm = tnum_mean_st[tr];
	
	vector <double> tnm_store, Li_store;
	for(auto ti = ti1; ti < ti2; ti++){
		tnm_store.push_back(tnm[ti]);
		Li_store.push_back(Li[ti]);
	}
	
	back.push_back(Back(TRANS_MEAN_ST,tr,ti1,tnm_store));
	back.push_back(Back(LI_MARKOV_POP,tr,ti1,Li_store));	
}


/// Updates the values for cpop_st
void StateSpecies::cpop_st_update(unsigned int ti, unsigned int ti_next, unsigned int c, int ma)
{
	for(auto tii = ti; tii < ti_next; tii++){
		cpop_st[tii][c] += ma;
	}				
	
	vector <double> vec; vec.push_back(ma);
	back.push_back(Back(CPOP_ST,ti,ti_next,c,vec));
}


/// Fits any observed transitions to events (up to final time t_end)
void StateSpecies::fit_obs_trans(double t_end)
{
	auto thresh = 0.0001*0.0001;
	
	for(auto i = 0u; i < sp.nindividual_in; i++){	
		const auto &indi = sp.individual[i];
		auto &ind = individual[i];
		auto &eve = ind.ev;
		
		for(const auto &ob : indi.obs){
			switch(ob.type){
			case OBS_SOURCE_EV: case OBS_TRANS_EV: case OBS_SINK_EV:
				{
					auto t = ob.tdiv;
					if(t < t_end){
						auto min = LARGE;
						unsigned int esel;
						for(auto e = 0u; e < eve.size(); e++){ // Finds the nearest event
							const auto &ev = eve[e];
							switch(ev.type){
							case NM_TRANS_EV: case M_TRANS_EV:
								{
									auto dt = ev.tdiv-t;
									if(dt*dt < min){ min = dt*dt; esel = e;}
								}
								break;
								
							default: break;
							}
						}
						
						if(min < thresh){
							auto &ev = eve[esel];
							if(!ev.observed){
								auto ill = false;
								
								if(esel > 0 && eve[esel-1].tdiv >= t) ill = true;
								
								if(esel+1 < eve.size() && eve[esel+1].tdiv <= t) ill = true;
										 
								const auto &tra = sp.tra_gl[ev.tr_gl];
								switch(ob.type){
								case OBS_SOURCE_EV: if(tra.i != UNSET) ill = true; break;
								case OBS_SINK_EV: if(tra.f != UNSET) ill = true; break;
								case OBS_TRANS_EV: break;
								default: break;
								}
								
								if(!ill){
									ev.tdiv = t;
									ev.observed = true;
								}
							}
						}
					}
				}
				
				default: break;
			}
		}
	}
}


/// Gets any rate warning associated with rates being too high
void StateSpecies::get_rate_warning(ParticleSpecies &part_sp) const
{
	auto rate_thresh = RATE_RECOMMEND/dt;

	auto K = sp.ncla;
	double dt_max_est = LARGE;
	
	vector < vector <bool> > tra_prob;
	tra_prob.resize(K);
	for(auto cl = 0u; cl < K; cl++){
		const auto &claa = sp.cla[cl];
		tra_prob[cl].resize(claa.ntra,false);  
	}

	// Works out maximum rates for different Markov equations
	vector <double> rmax_st;
	if(sp.type == INDIVIDUAL){
		for(auto m = 0u; m < sp.markov_eqn.size(); m++){
			auto rmax = 0.0; 
		
			const auto &mev = markov_eqn_vari[m];
			for(auto val : mev.value_t){
				if(val > rmax) rmax = val;
			}
			rmax_st.push_back(rmax);
		}
	}

	for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
		const auto &tra = sp.tra_gl[tr];
		
		if(tra.i == UNSET){ // Source transition
		}
		else{
			double rate = UNSET;
			if(sp.type == INDIVIDUAL){
				auto m = tra.markov_eqn_ref;
				if(m != UNSET) rate = rmax_st[m]/dt;
			}
			else{
				auto max = 0.0; 
				const auto &tms = tnum_mean_st[tr];	
				auto c = tra.i;
				for(auto ti = 0u; ti < T; ti++){
					auto pop = cpop_st[ti][c];
					if(pop > 0){
						auto ra = tms[ti]/pop;
						if(ra > max) max = ra;
					}
				}
				rate = max/dt;
			}
		
			if(rate != UNSET){
				if(rate > rate_thresh){
					tra_prob[tra.cl][tra.tr] = true;
				}
			
				auto dtmax = RATE_RECOMMEND/rate;
				if(dtmax < dt_max_est) dt_max_est = dtmax;
			}
		}
	}

	if(dt_max_est < dt){
		auto &trans_prob = part_sp.trans_prob;
		for(auto cl = 0u; cl < sp.ncla; cl++){
			const auto &claa = sp.cla[cl];
			for(auto tr = 0u; tr < claa.ntra; tr++){
				if(tra_prob[cl][tr]){
					TransProb tp; tp.cl = cl; tp.tr = tr;
					trans_prob.push_back(tp);
					if(trans_prob.size() >= TRANS_PROB_MAX) break;
				}
			}
			if(trans_prob.size() >= TRANS_PROB_MAX) break;
		}
	}

	part_sp.dt_max_est = dt_max_est;
}



/// Calculate an equation (used in interventions)
double StateSpecies::calculate(const EquationInfo &ei, unsigned int ti, const vector < vector <double> > &popcomb_t) const
{
	return eqn[ei.eq_ref].calculate(ti,popcomb_t[ti],param_val.precalc);						
}


/// Stores the values in markov_eqn_vari (for MBPs)
vector <double> StateSpecies::store_markov_eqn_vari() const 
{
	vector <double> vec;
	for(auto e = 0u; e < markov_eqn_vari.size(); e++){
		for(auto val : markov_eqn_vari[e].value_t) vec.push_back(val);
	}
	return vec;
}


/// Restores the values in markov_eqn_vari (for MBPs)
void StateSpecies::restore_markov_eqn_vari(const vector <double> &vec)
{
	auto i = 0u;
	for(auto e = 0u; e < markov_eqn_vari.size(); e++){
		for(auto &val : markov_eqn_vari[e].value_t){
			val = vec[i]; i++;
		}
	}
}


/// Sets event_div which gives the events in different divisions 
void StateSpecies::set_event_change_div()
{
	event_change_div.clear();
	event_change_div.resize(T);
	
	for(auto i = 0u; i < individual.size(); i++){
		const auto &ind = individual[i];
		auto c = UNSET;
		for(auto e = 0u; e < ind.ev.size(); e++){
			const auto &ev = ind.ev[e];
			auto tdiv = ev.tdiv;
			if(tdiv != 0){
				auto ti = get_ti(tdiv);
		
				EventChange ec;
				ec.i = i;
				ec.c_before = c;
				ec.c_after = ev.c_after;
				event_change_div[ti].push_back(ec);
			}
			c = ev.c_after;
		}
	}
}



/// Adds where infection comes from to individual transitions
void StateSpecies::setup_iif(const vector < vector <double> > &popnum_t, const vector < vector < vector <Poss> > > &pop_ind)
{
	for(auto &ind : individual){
		for(auto &ev : ind.ev){
			auto &iif = ev.ind_inf_from;
		
			if(ev.type == M_TRANS_EV && ev.inf_node_ref != UNSET){
				const auto &trg = sp.tra_gl[ev.tr_gl];
				if(trg.infection.type == TRANS_INFECTION){
					auto e = trg.markov_eqn_ref;
					if(e == UNSET) emsg("me not set");

					const auto &me = sp.markov_eqn[e];
					auto ti = get_ti(ev.tdiv);
					
					const auto &eq = eqn[me.eqn_ref];
					
					const auto &lin = eq.lin;
					if(!lin.on) emsg("The equation must be linear");

					auto tii = ti; 
					if(!me.time_vari) tii = 0;
					auto val = markov_eqn_vari[e].value_t[tii];
					if(val < VTINY){
						//emsg("A consistent transmission tree cannot be found.");
						iif.p = OUTSIDE_INF;
					}
					else{
						auto Npop = eq.pop_ref.size();
		
						auto j = UNSET;
						if(lin.multi_source){ // Samples from available sources (either populations of fro outside)		
							auto ss = eq.setup_source_sampler(ti,popnum_t[ti],param_val,popcombw_value);
							j = ss.sample_inf_source();
							if(j == UNSET) emsg("Error with source");
						}
						else{
							if(testing){
								if(Npop > 1) emsg("Npop wrong");
								if(Npop == 1 && lin.no_pop_precalc.type != ZERO) emsg("Npop wrong");
							}
							j = 0;
						}

						if(j == Npop){   // Selects no population
							iif.p = OUTSIDE_INF;
							iif.w = 1;
						}
						else{
							auto po = eq.pop_ref[j];
							
							const auto &pop = model.pop[po];
							auto p_inf = pop.p;
							
							const auto &list = pop_ind[ti][po];
							if(list.size() == 0) emsg("No individual in pop1");
							
							auto w = 1.0;
							
							unsigned int i;
							if(pop.ind_variation){
								auto pos = sample_possibility(list);		
								i = pos.i;
								w = pos.weight;
								if(testing){
									auto sum = 0.0;
									for(const auto &pos : list)	sum += pos.weight;
									if(dif(sum,popnum_t[ti][po],TINY)) emsg("Population wrong");
								}
							}
							else{
								auto k = (unsigned int)(ran()*list.size());
								i = list[k].i;
								
								if(testing){
									if(dif(list.size(),popnum_t[ti][po],TINY)) emsg("Population wrong");
								}
							}
							
							iif.p = p_inf;
							iif.i = i;
							iif.po = po;
							iif.pref = j;
							iif.w = w;
						}
					}
				}
			}
		}
	}
}


/// Calculate potential links between individuals
void StateSpecies::calc_poss_link(vector < vector <PossLink> > &poss_link, const vector < vector <double> > &popnum_t, const vector < vector < vector <Poss> > > &pop_ind)
{	
	for(auto i = 0u; i < individual.size(); i++){
		auto &ind = individual[i];
		for(auto &ev : ind.ev){	
			if(ev.type == M_TRANS_EV && ev.inf_node_ref != UNSET){
				const auto &trg = sp.tra_gl[ev.tr_gl];
				if(trg.infection.type == TRANS_INFECTION){
					auto e = trg.markov_eqn_ref;
					if(e == UNSET) emsg("me not set");

					const auto &me = sp.markov_eqn[e];
					auto ti = get_ti(ev.tdiv);
					
					const auto &eq = eqn[me.eqn_ref];
					
					const auto &lin = eq.lin;
					if(!lin.on) emsg("The equation must be linear");

					auto tii = ti; 
					if(!me.time_vari) tii = 0;
					auto val = markov_eqn_vari[e].value_t[tii];
					if(val < VTINY){
						ev.ind_inf_from.p = OUTSIDE_INF;
						ev.ind_inf_from.i = UNSET;
						ev.ind_inf_from.po = UNSET;
						ev.ind_inf_from.pref = UNSET;
						ev.ind_inf_from.w = 1;
					}
					else{
						auto Npop = eq.pop_ref.size();
		
						auto ss = eq.setup_source_sampler(ti,popnum_t[ti],param_val,popcombw_value);
						
						auto n = ev.inf_node_ref;
					
						if(n == UNSET) emsg("node not set");
						
						PossLink pl;
						auto &pl_iif = pl.iif;
						
						for(auto j = 0u; j <= Npop; j++){
							if(j == Npop){
								pl.prob = ss.val_store[j];
								pl_iif.p = OUTSIDE_INF;
								pl_iif.i = UNSET;
								pl_iif.po = UNSET;
								pl_iif.pref = UNSET;
								pl_iif.w = 1;
								poss_link[n].push_back(pl);
							}
							else{
								auto po = eq.pop_ref[j];
							
								const auto &pop = model.pop[po];
								auto p_inf = pop.p;
							
								const auto &list = pop_ind[ti][po];
								
								for(const auto &li : list){     
									pl_iif.p = p_inf;
									pl_iif.i = li.i;
									pl_iif.po = po;
									pl_iif.pref = j;
									pl_iif.w = li.weight;
									
									pl.prob = ss.val_store[j]*li.weight/list.size();
									poss_link[n].push_back(pl);
								}
							}
						}
					
						if(poss_link[n].size() == 0) emsg("No possible link");
					}
				}
			}
		}
	}
}


/// Removes transmission tree
void StateSpecies::remove_trans_tree()
{
	for(auto &ind : individual){
		for(auto &ev : ind.ev){
			auto &iif = ev.ind_inf_from;
			iif.p = UNSET;
			iif.i = UNSET;
			iif.po = UNSET;
			iif.pref = UNSET;
			iif.w = UNSET;
		}
	}
}


/// Gets the compartment value for a given individual at a given time
unsigned int StateSpecies::get_ind_c(unsigned int i, double ti) const 
{
	const auto &ev = individual[i].ev;
	auto c = UNSET;
	auto emax = ev.size();
	auto e = 0u;
	while(e < emax && (ev[e].tdiv < ti || ev[e].tdiv == 0)){
		c = ev[e].c_after;
		e++;
	}		
	
	return c;
}


/// Gets the transition rate for a Markov equation
double StateSpecies::get_tra_rate(double tdiv, unsigned int trg) const 
{							
	const auto &tra = sp.tra_gl[trg];
	auto m = tra.markov_eqn_ref;
	if(m == UNSET) return UNSET;
	
	const auto &mev = markov_eqn_vari[m];
	if(mev.time_vari){
		auto ti = get_ti(tdiv);
		return mev.value_t[ti];
	}
	
	return mev.value_t[0];
}


/// Modifies a transition normal distribution based on individual effects 
void StateSpecies::trans_norm_dist_ind_mod(TransNormDist &tnd, unsigned int trg, const Individual &ind) const 
{
	const auto &tra = sp.tra_gl[trg];
	const auto &eq = eqn[tra.dist_param[0].eq_ref];
	
	auto fac = eq.indfac(ind);
	if(fac == 1) return;
	
	switch(tra.type){
	case EXP_RATE: case EXP_RATE_NM: 
		tnd.grad *= fac;
		break;
		
	case EXP_MEAN: case EXP_MEAN_NM: 
		tnd.grad /= fac;
		break;
	
	case GAMMA: case ERLANG: case LOG_NORMAL: case WEIBULL: 
		tnd.mean *= fac;
		tnd.sd *= fac;
		break;
	
	case PERIOD: 
		break;
	}		
}


/// Gets a normal or exponential approximation to the event time distribution
TransNormDist StateSpecies::event_trans_norm_dist(unsigned int trg1, unsigned int trg2, double tmin, double tmax, const Individual &ind, const vector <TransNormDist> &trans_norm_dist) const
{
	TransNormDist tnd; 
	
	auto tnd1 = trans_norm_dist[trg1];
	if(tnd1.ind_mod) trans_norm_dist_ind_mod(tnd1,trg1,ind);
	
	if(trg2 == UNSET){  // No event after
		tnd = tnd1;
		if(tnd.on && tnd.type == NORM_DIST) tnd.mean += tmin;
		return tnd;
	}
	
	auto tnd2 = trans_norm_dist[trg2];
	if(tnd2.ind_mod) trans_norm_dist_ind_mod(tnd2,trg2,ind);
	
	if(!tnd1.on){
		tnd = tnd2;
		if(tnd.on){
			if(tnd.type == NORM_DIST) tnd.mean = tmax - tnd.mean;
			else tnd.grad *= -1;
		}
		
		return tnd;
	}

	if(!tnd2.on){
		tnd = tnd1;
		if(tnd.on && tnd.type == NORM_DIST) tnd.mean += tmin;
		return tnd;
	}
	
	// Combines together two distributions
	switch(tnd1.type){
	case EXP_DIST:
		switch(tnd2.type){
		case EXP_DIST:
			tnd = tnd1;
			tnd.grad -= tnd2.grad;
			break;
			
		case NORM_DIST:
			tnd = tnd2;
			tnd.mean = tmax - tnd2.mean + tnd.sd*tnd.sd*tnd1.grad;
			break;
		}
		break;
		
	case NORM_DIST:
		switch(tnd2.type){
		case EXP_DIST:
			tnd = tnd1;
			tnd.mean = tmin + tnd1.mean - tnd.sd*tnd.sd*tnd2.grad;
			break;
			
		case NORM_DIST:
			{
				auto m1 = tmin + tnd1.mean, var1 = tnd1.sd*tnd1.sd;
				auto m2 = tmax - tnd2.mean, var2 = tnd2.sd*tnd2.sd;
				
				tnd = tnd1;
				tnd.mean = (m1*var2 + m2*var1)/(var1+var2);
				tnd.sd = sqrt(var1*var2/(var1+var2));
			}
			break;
		}
		break;		
	}
	
	return tnd;
}


/// Provides a normal approximation to transition distributions
vector <TransNormDist> StateSpecies::get_trans_norm_dist() const
{
	vector <TransNormDist> trans_norm_dist;
	
	for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
		const auto &tra = sp.tra_gl[tr];
			
		TransNormDist tnd;
		tnd.ind_mod = false;
		
		if(tra.time_vari) tnd.on = false;
		else{
			tnd.on = true;
			
			switch(tra.type){
			case EXP_RATE: case EXP_MEAN:
				tnd.type = EXP_DIST;
				tnd.grad = -get_tra_rate(0,tr);			
				
				if(sp.markov_eqn[tra.markov_eqn_ref].ind_variation) tnd.ind_mod = true;	
				break;
		
			default:
				{
					const auto &nmt = sp.nm_trans[tra.nm_trans_ref];	
					const auto &ref = nmt.dist_param_eq_ref;

					const auto &precalc = param_val.precalc;
				
					vector <double> ref_val(ref.size());
					
					for(auto i = 0u; i < ref.size(); i++){	
						const auto &eq = eqn[ref[i]];
						ref_val[i] = eq.calculate_no_time(precalc);
						
						if(eq.ind_eff) tnd.ind_mod = true;		
					}
				
					switch(tra.type){
					case EXP_RATE_NM: 
						tnd.type = EXP_DIST;
						tnd.grad = -ref_val[0]*dt;
						break;
						
					case EXP_MEAN_NM: 
						tnd.type = EXP_DIST;
						tnd.grad = -dt/ref_val[0];
						break;
						
					default:
						{
							auto msd = get_mean_sd(tra.type,ref_val);
							tnd.type = NORM_DIST;
				
							tnd.mean = msd.mean;
							tnd.sd = msd.sd;
						}
						break;
					}
				}
				break;
			}
		}
		
		trans_norm_dist.push_back(tnd);
	}

	if(false){
		for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
			const auto &tra = sp.tra_gl[tr];
			const auto &tnd = trans_norm_dist[tr];
			
			cout << add_escape_char(tra.name) << ": ";
			if(!tnd.on) cout << "off";
			else{			
				if(tnd.type == EXP_DIST) cout << "EXP_DIST grad=" << tnd.grad;
				else  cout << "NORM_DIST mean=" << tnd.mean << " sd=" << tnd.sd;
			}
			cout << endl;
		}
		
		emsg("tnd");
	}
	
	return trans_norm_dist;
}


/// Samples from a transition normal distribution
double StateSpecies::sample_trans_norm_dist(const TransNormDist &tnd, double tmin, double tmax, string &warn) const 
{
	if(tnd.type == EXP_DIST){ // Samples from an exponential distribution
		auto tdif = tmax-tmin;
		if(tnd.grad < 0){       // Samples from start time
			auto r = -tnd.grad;
			auto umin = exp(-tdif*r);
			return tmin  - log(umin + (1-umin)*ran())/r;
		}
		else{                   // Samples from end time
			auto r = tnd.grad;
			auto umin = exp(-tdif*r);
			return tmax  + log(umin + (1-umin)*ran())/r;
		}
	}
	else{                     // Normal sample
		return normal_sample(tnd.mean,tnd.sd,warn);
	}
}
 
 
/// Probaiblity for sampling from a transition normal distribution
double StateSpecies::prob_trans_norm_dist(double t, const TransNormDist &tnd, double tmin, double tmax) const 
{
	if(tnd.type == EXP_DIST){ // Samples from an exponential distribution
		auto tdif = tmax-tmin;
		if(tnd.grad < 0){ // Samples from start time
			auto r = -tnd.grad;
			return log(r/(1-exp(-tdif*r))) - r*(t-tmin);
		}
		else{
			auto r = tnd.grad;
			return log(r/(1-exp(-tdif*r))) - r*(tmax-t);
		}
	}
	else{
		return normal_probability(t,tnd.mean,tnd.sd);
	}
}
