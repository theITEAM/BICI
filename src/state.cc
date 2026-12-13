// This file deals wiht the system state (i.e. the parameters and dynamics for all the species)

#include <string>
#include <sstream>
#include <iostream>
#include <fstream>
#include <cmath>
#include <algorithm>
 
using namespace std;

#include "state.hh"
#include "utils.hh"
#include "matrix.hh"
#include "ind_ev_sampler.hh"

/// Initialises the model 
State::State(const Model &model) : model(model)
{
	dif_thresh = DIF_THRESH;
	sample = UNSET;
	
	genetic_value.mut_rate = UNSET;
	genetic_value.seq_var = UNSET;
	genetic_value.nobs_not_infected = UNSET;
	genetic_value.maximise_gen_obs = true;
	trans_tree_on = false;
}


/// Initialises state;
void State::init()
{
	T = model.details.T;
	
	timer.resize(TIMER_MAX,0);
	update_timer.resize(AFFECT_MAX,0);
	restore_timer.resize(AFFECT_MAX,0);
	check_timer.resize(CHECK_MAX,0);
	
	popnum_t.resize(T);

	popcombw_value.resize(model.npopcombw,UNSET);
	for(auto i = 0u; i < model.npopcombw; i++){
		const auto &pcw = model.popcombw[i];
		const auto &it = pcw.it; 
		if(it.type == NUMERIC) popcombw_value[i] = model.constant.value[it.num];
	}

	popcomb_t.resize(T);
		
	map_pop.resize(model.pop.size(),false);
	map_popcomb.resize(model.popcomb.size(),false);
		
	dpop.resize(model.pop.size(),UNSET);
	//dpop.resize(model.npop,UNSET);
	//dpopcomb.resize(model.popcomb.size(),UNSET);
	
	nspecies = model.nspecies;
	for(auto p = 0u; p < nspecies; p++){
		vector <unsigned int> pop_affect;               // Lists populations affect by species
		//for(auto po = 0u; po < model.pop.size(); po++){
		for(auto po = 0u; po < model.npop; po++){
			if(model.pop[po].p == p) pop_affect.push_back(po);
		}
			
		StateSpecies ss(param_val,popcombw_value,model.eqn,model.species[p],model,pop_affect,model.mode,dif_thresh,dpop,dpop_list,trans_tree_on);
		species.push_back(ss);
	}
	
	initialise_update_ind_maps();
	initialise_local_map();
}


/// Simulate the state from parameter values, individual effects and initial conditions
void State::simulate(const PV &param_value, const vector <InitCondValue> &initc_val, IEstore ie_store, double val, double val2, bool sup) 
{
	param_val = param_value;

	print_diag("Start sim init");
	
	for(auto p = 0u; p < nspecies; p++){
		auto &ssp = species[p];
	
		ssp.init_cond_val = initc_val[p];
		ssp.simulate_init();

		ssp.simulate_individual_init();
	}
	
	set_ie_from_samp(ie_store);  // Sets IEs from posterior samples
	
	set_ie_from_data();          // Sets IEs if set-ind-effect is used

	ie_finalise();
	
	calculate_popcombw_value(false);
	
	individual_initial_state(0);
	
	print_diag("End sim init");
		
	simulate_iterate(0,T,val,val2,sup);
	
	print_diag("End sim iterate");
	//print_iif();
}


/// Resimulates the model for deterministic updates
void State::determinisitic_resimulate()
{
	for(auto p = 0u; p < nspecies; p++){
		auto &ssp = species[p];
		ssp.simulate_init();
	}
	
	calculate_popcombw_value(false);
	simulate_iterate(0,T);
}


/// Initialises individuals in the initial state (for IBM)
void State::individual_initial_state(double t)
{
	auto fl = false;
	for(const auto &ssp : species){ if(ssp.type == INDIVIDUAL) fl = true;}
	if(!fl) return;
			
	auto ti = get_ti(t);
	
	popnum_t[ti] = calculate_popnum();  
	popcomb_t[ti] = calculate_popcomb(ti);

	for(auto &ssp : species){
		if(ssp.type == INDIVIDUAL) ssp.activate_initial_state(t,popcomb_t);
	}
}


/// Simulate the state from parameter values, individual effects and initial conditions
void State::post_sim(const PV &param_value, const Sample &samp)
{
	param_val = param_value;
	
	auto t_start = calc_tdiv(model.details.ppc_t_start,model.details);	
	auto t_end = calc_tdiv(model.details.ppc_t_end,model.details);
	
	auto ti_start = get_ti(t_start);
	auto ti_end = get_ti(t_end);

	const auto &ind_key = model.ind_key_store[samp.ind_key_ref];

	for(auto p = 0u; p < model.species.size(); p++){
		auto &ssp = species[p];
		ssp.simulate_init();
		ssp.simulate_sample_init(ti_start,samp.species[p],ind_key);
	}
	
	auto ie_store = model.post_ie_store(samp);
	set_ie_from_samp(ie_store);
	
	set_ie_from_data();          // Sets IEs if set-ind-effect is used

	ie_finalise();
	
	set_ind_inf_from(ind_key);
	
	regenerate(ti_start,true,true);
	
	individual_initial_state(t_start);
	
	simulate_iterate(ti_start,ti_end);
}


/// Loads a sample
void State::load_samp(const PV &param_value, const Sample &samp)
{
	param_val = param_value;
	
	if(trans_tree_on) remove_trans_tree();
		
	const auto &ind_key = model.ind_key_store[samp.ind_key_ref];
	
	for(auto p = 0u; p < model.species.size(); p++){
		auto &ssp = species[p];
		ssp.simulate_init();
		ssp.simulate_sample_init(T,samp.species[p],ind_key);
	}
	
	auto ie_store = model.post_ie_store(samp);
	
	set_ie_from_samp(ie_store);
	
	set_ie_from_data();          // Sets IEs if set-ind-effect is used

	ie_finalise();
	
	set_ind_inf_from(ind_key);   // This converts from individual number on key to actual individual 
	
	regenerate(T,true,true);
	
	setup_transtree(false);
	
	likelihood_from_scratch();
	
	if(false){
		for(const auto &ind: species[0].individual){
			for(auto &ev :ind.ev){
				cout << ev.ind_inf_from.p << " " << ev.ind_inf_from.i << " iif" << endl; 
			}
		}
		emsg("iif");
	}
}


/// Once a simulation is setup this iterates equations
void State::simulate_iterate(unsigned int ti_start, unsigned int ti_end, double val, double val2, bool sup) 
{
	timer[SIM_ITERATE] -= clock();
	print_diag("Start sim iterate"); 
	
	for(auto ti = ti_start; ti < ti_end; ti++){	
		//cout << endl << ti << " ti" <<  endl;
		//if(true && ti%op_step == 0) print_cpop(ti);	
		//print_cpop(ti);	
		 
		//print_diag(tstr(ti)+"Start init");
		
		if(val != UNSET){
			auto fr = double(ti-ti_start)/(ti_end-ti_start);
			percentage(val+fr,val2,sup);
		}
		
		update_quantities(ti,ti_start,true,true,false);
	
		// For transmission trees calculates population of individuals
		timer[SIM_POPIND] -= clock();	
	
		auto pop_ind = calculate_pop_ind(); 
		timer[SIM_POPIND] += clock();
			
		if(ti+1 == ti_end){
			timer[SIM_CHECK] -= clock();	
			for(auto &ssp : species){
				ssp.check(ti,popcomb_t);
			}
			timer[SIM_CHECK] += clock();	
		}		
		
		for(auto &ssp : species){
			timer[SIM_UPDATE] -= clock();				
			switch(ssp.type){
			case INDIVIDUAL:
				ssp.update_individual_based(ti,popcomb_t);
				break;
				
			case POPULATION:
				ssp.update_population_based(ti,true);
				break;
			
			case DETERMINISTIC:
				ssp.update_population_based(ti,false);
				break;
			}
			timer[SIM_UPDATE] += clock();	
		}
	}
	
	dpop_clear();
	
	print_diag("Ensure all"); 
		
	if(model.mode == INF || model.mode == EXT) ensure_all_ind_event();

	if(false){
		cout << "PRINT" << endl;	
		for(auto p = 0u; p < nspecies; p++){
			auto &ssp = species[p];
			for(auto i = 0u; i < ssp.individual.size(); i++){
				ssp.print_ind(i);
				ssp.print_event("start",ssp.individual[i]);
			}	
		}	
		emsg("print event");
	}
	
	if(false){
		auto prob_sum = 0.0;
		for(const auto &ssp : species) prob_sum += ssp.prob_trans_tree;
		if(prob_sum != 0) cout << "Probability trans tree = " << prob_sum << endl;
	}
	
	if(false){
		auto sum = 0.0;
		for(auto i = 0u; i < TIMER_MAX; i++) sum += timer[i];
			
		for(auto i = 0u; i < TIMER_MAX; i++){
			cout << i << " " << 100*timer[i]/sum << " timer" << endl;
		}
	
		cout << 100*species[0].timer[UP_MARKOV]/sum << " UP_MARKOV" << endl;
		cout << 100*species[0].timer[SORT]/sum << " SORT" << endl;
		cout << 100*species[0].timer[ITER]/sum << " ITER" << endl;
		cout << 100*species[0].timer[CHECK]/sum << " CHECK" << endl;
	}

	if(false){
		cout << "precalc_value" << endl;
		ofstream fout("precalc_value.txt");
		for(auto i = 0u; i < model.precalc_eqn.pcalcu.size(); i++){
			const auto &ca = model.precalc_eqn.pcalcu[i];
			fout << i << ": " << param_val.precalc[ca.iref] << endl;
		}
	}
	
	// if(model.trans_tree && model.mode == SIM) setup_transtree();
	
	print_diag("Start like"); 
	
	timer[SIM_LIKE] -= clock();
	likelihood_from_scratch();
	timer[SIM_LIKE] += clock();

	print_diag("End like"); 
		
	timer[SIM_ITERATE] += clock();
	//emsg("sim done");
}


/// Clears dpop
void State::dpop_clear()
{
	for(auto po : dpop_list) dpop[po] = UNSET;
	dpop_list.clear();
}

	
/// Updates popnum_t, popcomb_t, optionally markov equation values and time-varying precalc
void State::update_quantities(unsigned int ti, unsigned int ti_start, bool calc_markov, bool calc_precalc, bool include_derive)
{
	// Sets markov equation values
	if(ti == ti_start){ 
		for(auto &ssp : species){
			switch(ssp.type){
			case INDIVIDUAL: ssp.set_ind_sim_c(ti); break;
			case POPULATION: case DETERMINISTIC: 
				if(ti == 0) ssp.set_init_cpop(); 
				//else ssp.cpop = ssp.cpop_st[ti];
				break;
			}
		}

		popnum_t[ti] = calculate_popnum(include_derive);  
	
		popcomb_t[ti] = calculate_popcomb(ti,include_derive);
	
		if(calc_markov){
			for(auto p = 0u; p < model.nspecies; p++){
				species[p].markov_update = model.species[p].markov_update_t[0];
			}
		}
	}
	else{
		timer[SIM_NEXTPOP] -= clock();				
		popnum_t[ti] = popnum_t[ti-1];
		popcomb_t[ti] = popcomb_t[ti-1];
			
		auto &pop = popnum_t[ti];
		auto &popcomb = popcomb_t[ti];
		
		const auto &mpop = model.pop;
		
		if(calc_markov){
			for(auto p = 0u; p < model.nspecies; p++){
				species[p].markov_update = model.species[p].markov_update_t[ti];
			}
		}
	
		for(auto po : dpop_list){
			auto p1 = pop[po];
			pop[po] += dpop[po];
			
			dpop[po] = UNSET;
			auto p2 = pop[po];
			if(calc_markov){
				for(const auto &mer : mpop[po].markov_eqn_ref){
					auto &ssp = species[mer.p];
					for(auto e : mer.list) ssp.markov_update[e] = FULL_ME_UPDATE;
				}
			}
			
			if(p1 < 0) p1 = 0;
			if(p2 < 0) p2 = 0;
			auto dp = p2-p1;
		
			for(const auto &pcr : model.pop[po].popcomb_ref){
				popcomb[pcr.pcref] += dp*popcombw_value[pcr.wref];
			}
			
			if(include_derive){
				for(const auto &pcr : model.pop[po].popcomb_ref_derive){
					popcomb[pcr.pcref] += dp*popcombw_value[pcr.wref];
				}
			}
		}
	
		dpop_list.clear();
		timer[SIM_NEXTPOP] += clock();		
	}
	
	// Initialises any precalc values that depend on time
	if(calc_precalc){
		timer[SIM_PRECALC] -= clock();
		model.param_spec_precalc_time(ti,popcomb_t,param_val,false);
		
		//timer[SIM_PRECALC] -= clock();
		//model.dynamic_param_calc(ti,popcomb_t,param_val,timer[SIM_TEMP1],timer[SIM_TEMP2]);
		timer[SIM_PRECALC] += clock();
	}
	
	if(calc_markov){
		timer[SIM_MARKOV] -= clock();
		for(auto &ssp : species){
			ssp.update_markov_value(ti,popcomb_t[ti]);
		}
		timer[SIM_MARKOV] += clock();
	}
}

	
/// Ensures that all individuals have event
// (If the model has a source its possible simulation results in no event
void State::ensure_all_ind_event()
{
	const auto &precalc = param_val.precalc;
	
	for(auto p = 0u; p < species.size(); p++){
		const auto &sp = model.species[p];
		auto &ssp = species[p];
		
		if(sp.type == INDIVIDUAL && sp.contains_source){	
			IndEvSampler ind_ev_samp(ssp.markov_eqn_vari,ssp.individual,model.details,sp,ssp.obs_eqn_value,ssp.obs_trans_eqn_value,model.eqn,genetic_value.inf_node,precalc,popcomb_t);
	
			for(auto i = 0u; i < sp.nindividual_obs; i++){
				auto &ev = ssp.individual[i].ev;
				if(ev.size() == 0){
					const auto &indd = sp.individual[i];
					
					if(indd.obs.size() == 0) emsg("Should be non-zero");
					auto trange = ssp.source_time_range(indd);
					
					auto f = 0.9;
					auto t = (1-f)*trange.tdivmin+f*trange.tdivmax;
					
					auto c = (unsigned int)(ran()*sp.comp_gl.size());
					IndInfFrom inf_from;
					auto e_init = ssp.get_event(ENTER_EV,i,UNSET,UNSET,UNSET,c,t,inf_from);
			
					auto temp = 0.0;
					ev = ind_ev_samp.simulate_events(i,e_init,temp,indd.trig_ev_ref);
				}
			}
		}
	}
}


/// Calcualtes derived quantities
vector <DeriveOutput> State::derive_calculate(bool store_state)
{
	vector <DeriveOutput> output;
	
	timer[DERIVE_PRECALC_TIMER] -= clock();
	
	vector < vector < vector <double> > > der_value; 
	
	const auto &precalc = param_val.precalc;
	
	model.precalc_eqn.calculate(model.spec_precalc_derive,param_val,false);
	
	timer[DERIVE_PRECALC_TIMER] += clock();
	
	timer[DERIVE_TIMER] -= clock();

	if(equation_check){
		check("Before check eq");
	}
	
	if(model.npop != model.pop.size()) regenerate(T,false,false,true);

	for(const auto &der : model.derive){
		DeriveOutput op;
		vector < vector <double> > d_value;
		if((store_state && der.time_dep) || (!store_state && !der.time_dep)){
			if(der.func.on){
				auto value = calculate_df(der.func);
				auto val_str = compact_vector(value);
				op.value_str.push_back(val_str);
				d_value.push_back(value);
			}
			else{
				for(auto i = 0u; i < der.eq.size(); i++){
					auto &eqn = model.eqn[der.eq[i].eq_ref];
					vector <double> value;
					
					string val_str;
					if(der.time_dep == false){
						auto val = eqn.calculate_derive(UNSET,popcomb_t,precalc,der_value);
						val_str = tstr(val);
						value.push_back(val);
					}
					else{
						for(auto ti = 0u; ti < T; ti++){	
							auto val = eqn.calculate_derive(ti,popcomb_t,precalc,der_value);
							value.push_back(val);
						}
						val_str = compact_vector(value);
					}
					d_value.push_back(value);
				
					op.value_str.push_back(val_str);
				}
			}
		}
		
		output.push_back(op);
		der_value.push_back(d_value);
	}
	
	
	if(equation_check){
		model.check_equation_values(popnum_t,popcomb_t,param_val,der_value);
	}
	
	if(model.npop != model.pop.size()) regenerate(T,false,false,false);
	
	timer[DERIVE_TIMER] += clock();
	
	return output;
}


/// Calculates derived functions
vector <double> State::calculate_df(const DerFunc &df) const
{
	vector <double> vec;
	vector < vector <double> > F, S, Sinv, V;
	
	auto &F_eq = df.F_eq;
	auto &S_eq = df.S_eq;
	auto &Feq_ref = df.Feq_ref;
	auto &Seq_ref = df.Seq_ref;
	
	auto N = F_eq.size();
	
	F.resize(N); S.resize(N); 
	for(auto c = 0u; c < N; c++){ F[c].resize(N); S[c].resize(N);}
	
	const auto &sp = model.species[0];
	const auto &ssp = species[0];
	 
	const auto &precalc = param_val.precalc;
	 
	// Initial guess for eigen vector
	vector <double> evec(N);
	for(auto i = 0u; i < N; i++) evec[i] = ran();
		
	auto cpop = ssp.cpop_st;
	if(sp.type == INDIVIDUAL) cpop = ssp.ibm_cpop_st();
		
	auto type = df.type;
	
	// Computational approach to RN
	if(type == RNC || type == GTC){
		const auto &ref = df.ref;
		auto dt = model.details.dt;
		
		// Gets which individuals are in which populations
		auto pop_ind = calculate_pop_ind_total(); 

		// Gets periods over which individuals are infected
		auto inf_period = ssp.get_inf_period(ref);
		
		// Goes through infection events and allocates contributions to individuals
		for(const auto &ind : ssp.individual){
			for(const auto &ev : ind.ev){
				if(ev.type == M_TRANS_EV){
					const auto &tr = sp.tra_gl[ev.tr_gl];
					if(tr.i != UNSET && tr.f != UNSET){
						if(ref[tr.i] == UNSET && ref[tr.f] != UNSET){
							auto t = ev.tdiv;
							auto ti = get_ti(t);
							
							const auto &eqn = model.eqn[tr.dist_param[0].eq_ref];
							const auto &lin = eqn.lin;
							if(!lin.on) emsg("Linearisation should be on");
							
							// Generates a list of all individuals which could have cause infection
							vector <Poss> inf_pos;
							auto sum = 0.0;
							for(auto k = 0u; k < eqn.pop_ref.size(); k++){
								auto po = eqn.pop_ref[k];
								auto val = eqn.calculate_pop_grad(k,ti,popcombw_value,precalc);
								for(auto poss : pop_ind[ti][po]){
									poss.weight *= val;
									inf_pos.push_back(poss);
									sum += poss.weight;
								}
								
								for(auto &pos : inf_pos){
									auto i = pos.i;
									auto k = 0u;
									while(k < inf_period[i].size() && t > inf_period[i][k].end_inf) k++;	
									if(k == inf_period[i].size()) emsg("Could not find in period");
									
									auto val = pos.weight/sum;
									
									inf_period[i][k].num_inf += val;
									inf_period[i][k].num_inf_t += val*(t-inf_period[i][k].start)*dt;
								}					
							}
						}
					}
				}
			}						
		}
	
		vec.resize(T,0);
		vector <double> num(T,0);
		for(auto i = 0u; i < inf_period.size(); i++){
			for(const auto &ip : inf_period[i]){
				auto start = ip.start;
				auto end = ip.end;
				auto ww = 1.0;
				//auto ww = 1.0/(end-start); // This seems to give values too small
				auto val = ip.num_inf;
				if(type == GTC){
					val = ip.num_inf_t/(ip.num_inf+TINY);
				}				
				auto ti = get_ti(start);
				auto ti_end = get_ti(end);
				if(ti == ti_end){
					auto w = ww*(end-start);
					vec[ti] += val*w;
					num[ti] += w;
				}
				else{
					auto wi = ww*(ti+1-start);
					vec[ti] += val*wi;
					num[ti] += wi;
					
					for(auto tii = ti+1; tii < ti_end; tii++){
						auto w = ww;
						vec[tii] += val*w;
						num[tii] += w;
					}
					
					auto wf = ww*(end-ti_end);
					vec[ti_end] += val*wf;
					num[ti_end] += wf;	
				}
			}
		}
		
		for(auto ti = 0u; ti < T; ti++) vec[ti] /= (num[ti]+TINY);
	
		if(false){
			for(auto i = 0u; i < inf_period.size(); i++){
				cout << i << ": ";
				for(auto inf : inf_period[i]){
					cout << inf.num_inf << "  ";
				}
				cout << endl;
			}
			emsg("inf_ period");
		}
	}
	else{
		for(auto ti = 0u; ti < T; ti++){	
			vector <double> Fvalue;
			for(auto i = 0u; i < Feq_ref.size(); i++){
				const auto &fe = Feq_ref[i];
				const auto &eqn = model.eqn[fe.e];
				auto val = eqn.calculate_pop_grad(fe.i,ti,popcombw_value,precalc);
				Fvalue.push_back(val);
			}
			
			vector <double> Svalue;
			for(auto i = 0u; i < Seq_ref.size(); i++){
				const auto &se = Seq_ref[i];
				
				// Calculates any branching factor
				auto bp = 1.0;  
				if(se.m != UNSET){
					const auto &nmt = sp.nm_trans[se.m];
					const auto &eqn = model.eqn[nmt.bp_eq];
					
					bp = eqn.calculate_no_popcomb(ti,precalc);
					if(nmt.all_branches){
						auto bp_tot = 0.0;
						for(auto bp_eq : nmt.bp_all_eq){
							const auto &eqn = model.eqn[bp_eq];
							bp_tot += eqn.calculate_no_popcomb(ti,precalc);
						}
						bp /= bp_tot;
					}
				}
			
				const auto &eqn = model.eqn[se.e];
				auto val = eqn.calculate_no_popcomb(ti,precalc);
				
				switch(se.type){
				case EXP_RATE: case EXP_RATE_NM: 
					Svalue.push_back(bp*val);
					break;
				case EXP_MEAN: case EXP_MEAN_NM: case GAMMA: 
				case ERLANG: case LOG_NORMAL: case PERIOD: 
					Svalue.push_back(bp/(val+TINY));
					break;
					
				case WEIBULL: emsg("Should not be weibull"); break; 
				}
			}
			
			for(auto c = 0u; c < N; c++){
				for(auto cc = 0u; cc < N; cc++){
					auto Fsum = 0.0;
					for(const auto &re : F_eq[c][cc]){
						if(type == RN || type == GT) Fsum += Fvalue[re.k]*cpop[0][re.c_from];
						else Fsum += Fvalue[re.k]*cpop[ti][re.c_from];
					}
					F[c][cc] = Fsum;
					
					auto Ssum = 0.0;
					for(const auto &re : S_eq[c][cc]){
						Ssum += Svalue[re.k]*re.sign;
					}
					S[c][cc] = Ssum;
				}
			}
			
			//print_matrix("F",F);
			//print_matrix("S",S);
			
			Sinv = invert_matrix(S);
			V = matrix_mult(F,Sinv);
			
			auto Rval = largest_eigenvalue(V,evec);
				
			switch(type){
			case RN: case RNE:
				vec.push_back(Rval);
				break;
				
			case GT: case GTE:
				{
					auto Z = matrix_mult(Sinv,evec);
					vector <double> tau(N,0);
					for(auto c = 0u; c < N; c++){
						for(auto e : df.tau_eq[c]){
							tau[c] += 1.0/Svalue[e];
						}
						tau[c] += 0.5/S[c][c];
					}
					
					auto sum_top = 0.0, sum_bot = 0.0;
					for(auto c = 0u; c < N; c++){
						for(auto cc = 0u; cc < N; cc++){
							sum_top += F[c][cc]*tau[cc]*Z[cc];
							sum_bot += F[c][cc]*Z[cc];
						}
					}
					vec.push_back(sum_top/(sum_bot+TINY));
				}
				break;
			
			default: emsg("op not here1"); break;
			}
		}
	}
	vec.push_back(vec[vec.size()-1]);
	
	return vec;
}
	
	
/// Compactifies a vector into a string
string State::compact_vector(const vector <double> &value) const
{
	string st;

	auto i = 0u;
	while(i < value.size()){
		auto val = value[i];
		auto ist = i;
		while(i+1 < value.size() && value[i+1] == val) i++;
		i++;
		
		if(ist != 0) st += "|";
		st += tstr(val);
		auto num = i-ist;
		if(num > 1) st += "*"+tstr(num);
	}
	
	return st;
}

/*
/// Works out values for the spline based on the parameter vector
void State::spline_init()
{
	for(auto j = 0u; j < model.spline.size(); j++){
		const auto &spline = model.spline[j];
		const auto &div = spline.div;
		auto &val = spline_val[j].val;
		
		if(spline.constant == false){
			for(auto ti = 0u; ti < T; ti++){
				auto f = div[ti].f;
				val[ti] = param_val[div[ti].th1]*f + param_val[div[ti].th2]*(1-f);
			}
		}
		else val = spline.const_val;
	}
}
*/


/// Prints cpop to the console
void State::print_cpop(unsigned int ti) const 
{
	if(com_op == true) return;
	
	cout << model.timepoint[ti] << ": ";
	
	for(auto p = 0u; p < nspecies; p++){
		const auto &sp = model.species[p];
		const auto &ssp = species[p];
		if(nspecies > 1) cout << model.species[p].name << " - ";
		
		const auto C = sp.comp_gl.size();
		vector <double> num(C,0);
		auto n = 0u;
		for(auto c = 0u; c < C; c++){
			const auto &co = sp.comp_gl[c];
			if(co.erlang_hidden){ num[co.erlang_c_start] += ssp.cpop[c];}
			else{ num[c] += ssp.cpop[c]; n++;}
		}
		
		if(n <= 10){
			for(auto c = 0u; c < C; c++){
				const auto &co = sp.comp_gl[c];
				if(!co.erlang_hidden){
					cout << sp.comp_gl[c].name <<"=" << num[c] << " ";
				}
			}
		}
		else{
			// Looks at just the first classification
			auto cl = 0;
			
			const auto &claa = sp.cla[cl]; 
			const auto CC = claa.ncomp;
			
			auto nn = 0u;
			for(auto cc = 0u; cc < CC; cc++){
				if(!claa.comp[cc].erlang_hidden) nn++;
			}
			if(nn < 10){
				vector <double> numC(CC,0);
				for(auto c = 0u; c < C; c++){
					numC[sp.comp_gl[c].cla_comp[cl]] += num[c];
				}
				
				for(auto cc = 0u; cc < CC; cc++){
					if(!claa.comp[cc].erlang_hidden){
						cout << claa.comp[cc].name << "=" << numC[cc] << " ";
					}
				}
			}
			else{
				cout << "P=" << sum(num) << " ";
			}
		}
		
		cout << "   ";
	}
	cout << endl;
}


/// Calculates the likelihood for all parts of the model
void State::calculate_likelihood()
{
	prior_prob = model.prior_prob(param_val);
	
	prior_ieg = model.prior_ieg_all(param_val);
	
	dist_prob = model.dist_prob(param_val);
	
	spline_prior = model.spline_prior(param_val);
	
	auto all_time = seq_vec(T);

	for(auto p = 0u; p < nspecies; p++){
		const auto &sp = model.species[p];
		auto &ssp = species[p];

		ssp.calculate_obs_eqn(seq_vec(sp.obs_eqn.size()));

		switch(ssp.type){
		case INDIVIDUAL:
			{
				for(auto m = 0u; m < sp.obs_trans_eqn.size(); m++){
					auto temp = 0.0;
					ssp.likelihood_unobs_trans(m,all_time,temp);
				}

				for(auto g = 0u; g < ssp.ind_eff_group_sampler.size(); g++){
					auto temp = 0.0;
					ssp.likelihood_indeff_group(g,temp);
				}

				ssp.Li_markov.resize(ssp.N);
				for(auto e = 0u; e < ssp.N; e++){
					auto &me_vari = ssp.markov_eqn_vari[e];
					ssp.Li_markov[e].resize(me_vari.div.size());
					auto temp = 0.0;
					auto list = seq_vec(me_vari.div.size());
					ssp.likelihood_markov(e,list,temp);
				}
			
				for(auto i = 0u; i < sp.nm_trans.size(); i++){
					auto temp = 0.0;
					ssp.likelihood_nm_trans(i,all_time,popcomb_t,temp);
					ssp.likelihood_nm_trans_bp(i,all_time,popcomb_t,temp);
				}
				
				for(auto i = 0u; i < sp.nm_trans_incomp.size(); i++){
					auto temp = 0.0;
					ssp.likelihood_nm_trans_incomp(i,all_time,popcomb_t,temp);
				}

				ssp.Li_obs_ind.resize(sp.nindividual_in);	
				auto temp = 0.0;
				ssp.likelihood_obs_ind(seq_vec(sp.nindividual_in),temp);
			}
			break;
			
		case POPULATION: 
			ssp.likelihood_pop();
			break;
			
		case DETERMINISTIC:
			break;
		}

		ssp.calculate_pop_data_cgl_trgl();
		
		auto temp = 0.0;
		ssp.Li_obs_pop.resize(sp.pop_data.size());
		ssp.likelihood_obs_pop(seq_vec(sp.pop_data.size()),temp);
		
		ssp.Li_obs_pop_trans.resize(sp.pop_trans_data.size());
		ssp.likelihood_obs_pop_trans(seq_vec(sp.pop_trans_data.size()),temp);
		
		ssp.likelihood_init_cond(temp);
	}

	calculate_like();
}


/// Calculates the overall likelihood 
void State::calculate_like()
{
	like.prior = 0; like.prior_bounded = sum(prior_ieg);
	for(auto i = 0u; i < model.param_vec.size(); i++){
		if(model.is_prior_bounded(i)) like.prior_bounded += prior_prob[i];
		else like.prior += prior_prob[i];
	}
	 
	like.dist = sum(dist_prob);
	like.spline_prior = sum(spline_prior);
	
	like.init_cond = 0;
	like.init_cond_prior = 0;
	prior_init_cond(like.init_cond_prior);
	like.markov = 0;
	like.nm_trans = 0;
	like.genetic_process = likelihood_genetic_process();
	like.genetic_obs = likelihood_genetic_obs(genetic_value.gen_dif); 
	like.ie = 0;
	like.obs = 0;
	for(auto p = 0u; p < nspecies; p++){
		auto &ssp = species[p];
		
		like.obs += sum(ssp.Li_obs_ind) + sum(ssp.Li_obs_pop) + sum(ssp.Li_obs_pop_trans)
						+ sum_mult(ssp.obs_trans_eqn_value,ssp.obs_trans_eqn_num);
	
		like.init_cond += ssp.Li_init_cond;
	
		switch(ssp.type){
		case INDIVIDUAL:
			like.markov += sum(ssp.Li_markov);
			
			{
				auto Li_nm = 0.0; 
				
				for(const auto &ind : ssp.individual){
					for(const auto &ev : ind.ev){
						if(ev.type == NM_TRANS_EV){
							Li_nm += ev.Li + ev.Li_bp;
						}
					}
					
					for(const auto &inmtr : ind.incomp_ref){
						if(inmtr.on) Li_nm += inmtr.Li;
					}
				}
				
				like.nm_trans += Li_nm;
			}
			
			like.ie += sum(ssp.Li_ie);
			break;
			
		case POPULATION:
			like.markov += sum(ssp.Li_markov_pop);
			break;
			
		case DETERMINISTIC:
			break;
		}
	}
}


/// Accept changes in update_ind
void State::accept_update_ind(const UpdateIndInfo &uii)
{
	accept(uii.like_ch);
	gen_change_update(uii.gc);
	if(model.species[uii.p].trans_tree) update_popnum_ind(uii.p,uii.i);
}


/// Accepts a change in likelihood to the state
void State::accept(const Like &like_ch)
{
	like.init_cond += like_ch.init_cond;
	like.init_cond_prior += like_ch.init_cond_prior;
	like.obs += like_ch.obs;
	like.prior += like_ch.prior;
	like.prior_bounded += like_ch.prior_bounded;
	like.dist += like_ch.dist;
	like.ie += like_ch.ie;
	like.spline_prior += like_ch.spline_prior;
	like.markov += like_ch.markov;
	like.nm_trans += like_ch.nm_trans;
	like.genetic_process += like_ch.genetic_process;
	like.genetic_obs += like_ch.genetic_obs;
	
	param_val.clear();
	popcomb_store.clear();
	back_init();
}


/// Accepts a change in likelihood to the state
void State::reject()
{
	param_val.clear();
	popcomb_store.clear();
	back_init();
}


/// Updates state based on a change in parameters
Like State::update_param(const vector <AffectLike> &affect_like)
{	
	Like like_ch;
	
	change.clear();
	
	auto K = affect_like.size();
	for(auto i = 0u; i < K; i++){
		const auto &alike = affect_like[i];
		
		auto ty = alike.type;
		
		update_timer[alike.type] -= clock();
	
		switch(ty){
		case OBS_EQN_AFFECT:
			{
				change_add(species[alike.num].calculate_obs_eqn(alike.list));
			}
			break;
			
		case LIKE_UNOBS_TRANS_AFFECT:
			{
				change_add(species[alike.num].likelihood_unobs_trans(alike.num2,alike.list,like_ch.obs));
			}
			break;

		case POP_DATA_CGL_TGL_AFFECT:
			{
				change_add(species[alike.num].calculate_pop_data_cgl_trgl());
			}
			break;
		
		case LIKE_INIT_COND_AFFECT:
			{
				change_add(species[alike.num].likelihood_init_cond(like_ch.init_cond));
			}
			break;
			
		case PRIOR_INIT_COND_AFFECT:
			{
				change_add(prior_init_cond(like_ch.init_cond_prior));
			}
			break;
			
		case LIKE_OBS_IND_AFFECT:
			{
				change_add(species[alike.num].likelihood_obs_ind(alike.list,like_ch.obs));
			}
			break;
			
		case LIKE_OBS_POP_AFFECT:
			{
				change_add(species[alike.num].likelihood_obs_pop(alike.list,like_ch.obs));
			}
			break;
			
		case LIKE_OBS_POP_TRANS_AFFECT:
			{
				change_add(species[alike.num].likelihood_obs_pop_trans(alike.list,like_ch.obs));
			}
			break;
		
		case MARKOV_POP_AFFECT:
			{
				change_add(species[alike.num].likelihood_pop_change(alike.num2,alike.list,like_ch.markov));
			}
			break;
		
		case LIKE_IE_AFFECT:
			{
				change_add(species[alike.num].likelihood_indeff_group(alike.num2,like_ch.ie));
			}
			break;
			
		case EXP_IE_AFFECT:
			{
				emsg("Should not be here13");
				//change_add(species[alike.num].recalculate_exp_ie(alike.num2));
			}
			break;
			
		case OMEGA_AFFECT:
			{
				emsg("Should not be here14");
				//change_add(species[alike.num].calculate_omega(alike.num2));
			}
			break;
			
		case NM_TRANS_AFFECT:
			{
				change_add(species[alike.num].likelihood_nm_trans(alike.num2,alike.list,popcomb_t,like_ch.nm_trans));
			}
			break;
			
		case NM_TRANS_BP_AFFECT:
			{
				change_add(species[alike.num].likelihood_nm_trans_bp(alike.num2,alike.list,popcomb_t,like_ch.nm_trans));
			}
			break;
			
		case NM_TRANS_INCOMP_AFFECT:
			{
				change_add(species[alike.num].likelihood_nm_trans_incomp(alike.num2,alike.list,popcomb_t,like_ch.nm_trans));
			}
			break;
		
		/*
		case POP_AFFECT:
			{	
				change_add(recalculate_population(alike.list));
			}
			break;
		*/
		
		case SPLINE_PRIOR_AFFECT:
			{
				change_add(model.recalculate_spline_prior(alike.num,spline_prior,param_val,like_ch.spline_prior));
			}
			break;
		
		case IEG_PRIOR_AFFECT:
			{
				change_add(model.recalculate_ieg_prior(alike.num,prior_ieg,param_val,like_ch.prior_bounded));
			}
			break;
			
		case PRIOR_AFFECT:
			{
				//cout << like_ch.prior << " " << like_ch.prior_bounded
				change_add(model.recalculate_prior(alike.num,prior_prob,param_val,like_ch.prior,like_ch.prior_bounded));
			}
			break;
			
		case DIST_AFFECT:
			{
				change_add(model.recalculate_dist(alike.num,dist_prob,param_val,like_ch.dist));
			}
			break;
		
		case MARKOV_VALUE_AFFECT:   // Updates markov value on Markov transition
			{
				auto p = alike.num, e = alike.num2;
				change_add(species[p].markov_value_calc(e,alike.list,popcomb_t));
			} 
			break;
			
		case INDFAC_INT_AFFECT:      // Updates div.indfac_int on Markov transition
			{
				auto p = alike.num;
				change_add(species[p].likelihood_indfac_int());
			}
			break;
			
		case EXP_FE_AFFECT:      // Updates exp_fe on individual
			{
				emsg("Should not be here15");
				//auto p = alike.num, f = alike.num2;
				//change_add(species[p].set_exp_fe(f));
			}
			break;
			
		case MARKOV_LIKE_AFFECT: // Updates the Markov liklihood
			{
				auto p = alike.num, e = alike.num2;	
				change_add(species[p].likelihood_markov(e,alike.list,like_ch.markov));
			}
			break;

		case LIKE_GENETIC_PROCESS_AFFECT:
			{
				like_ch.genetic_process = likelihood_genetic_process() - like.genetic_process;
				change_add();
			}
			break;
			
		case GENETIC_VALUE_AFFECT:
			{
				change_add(set_genetic_param());
			}
			break;
			
		case LIKE_GENETIC_OBS_AFFECT:
			{
				like_ch.genetic_obs = likelihood_genetic_obs(genetic_value.gen_dif) - like.genetic_obs;
				change_add();
			}
			break;
			
		case IIF_W_AFFECT:
			{	
				change_add(recalculate_iif_w());
			}
			break;
			
		case POPNUM_IND_W_AFFECT:
			{	
				change_add(recalculate_popnum_ind_w(alike.num));
			}
			break;
			
		case AFFECT_MAX: break;
		}
		
		update_timer[alike.type] += clock();
	}
	
	return like_ch;
}


/// Restores state to as before proposal
void State::restore(const vector <AffectLike> &affect_like)
{	
	for(auto i = 0u; i < change.size(); i++){
		const auto &alike = affect_like[i];
		const auto &vec = change[i].vec;
		const auto &li = alike.list;
		
		restore_timer[alike.type] -= clock();
		
		switch(alike.type){	
		case OBS_EQN_AFFECT:
			{
				auto p = alike.num;
				for(auto k = 0u; k < li.size(); k++) species[p].obs_eqn_value[li[k]] = vec[k];	
			}
			break;
			
		case LIKE_UNOBS_TRANS_AFFECT:
			{
				auto p = alike.num;
				auto &otev = species[p].obs_trans_eqn_value[alike.num2];
				for(auto k = 0u; k < li.size(); k++) otev[li[k]] = vec[k];	
			}
			break;
			
		case POP_DATA_CGL_TGL_AFFECT:
			{
				species[alike.num].restore_pop_data_cgl_trgl(vec);
			}
			break;
		
		case LIKE_INIT_COND_AFFECT:
			{
				species[alike.num].Li_init_cond = vec[0];
			}
			break;
			
		case PRIOR_INIT_COND_AFFECT:
			{
				like.init_cond_prior = vec[0]; 
			}
			break;
			
		case LIKE_OBS_IND_AFFECT:
			{
				auto p = alike.num;
				for(auto k = 0u; k < li.size(); k++) species[p].Li_obs_ind[li[k]] = vec[k];	
			}
			break;
			
		case LIKE_OBS_POP_AFFECT:
			{
				auto p = alike.num;
				auto k = 0u;
				for(auto i : li){ 
					species[p].Li_obs_pop[i] = vec[k]; k++;
					species[p].pop_data_num[i] = vec[k]; k++;
				}
				if(k != vec.size()) emsg("Problem with k");
			}
			break;
			
		case LIKE_OBS_POP_TRANS_AFFECT:
			{
				auto p = alike.num;
				auto k = 0u;
				for(auto i : li){ 
					species[p].Li_obs_pop_trans[i] = vec[k]; k++;
					species[p].pop_trans_data_num[i] = vec[k]; k++;
				}
				if(k != vec.size()) emsg("Problem with k");
			}
			break;
		
		case MARKOV_POP_AFFECT:
			{
				species[alike.num].likelihood_pop_change_restore(alike.num2,alike.list,vec);
			}
			break;
			
		case LIKE_IE_AFFECT:
			{
				species[alike.num].Li_ie[alike.num2] = change[i].num;
			}
			break;
			
		case EXP_IE_AFFECT:
			{
				emsg("Should not be here16");
				//species[alike.num].recalculate_exp_ie_restore(alike.num2,vec);
			}
			break;
			
		case OMEGA_AFFECT:
			{
				emsg("Should not be here17");
				//species[alike.num].calculate_omega_restore(alike.num2,vec);
			}
			break;
			
		case NM_TRANS_AFFECT:
			{	
				species[alike.num].likelihood_nm_trans_restore(alike.num2,li,vec);				
			}
			break;
			
		case NM_TRANS_BP_AFFECT:
			{
				species[alike.num].likelihood_nm_trans_bp_restore(alike.num2,li,vec);					
			}
			break;
			
		case NM_TRANS_INCOMP_AFFECT:
			{	
				species[alike.num].likelihood_nm_trans_incomp_restore(alike.num2,li,vec);				
			}
			break;

		/*
		case POP_AFFECT:
			{
				recalculate_population_restore(alike.list,vec);
			}
			break;
		*/
		
		case SPLINE_PRIOR_AFFECT:
			{
				spline_prior[alike.num] = change[i].num;
			}
			break;
			
		case IEG_PRIOR_AFFECT:
			{
				prior_ieg[alike.num] = change[i].num;
			}
			break;
			
		case PRIOR_AFFECT:
			{
				prior_prob[alike.num] = change[i].num;
			}
			break;
			
		case DIST_AFFECT:
			{
				dist_prob[alike.num] = change[i].num;
			}
			break;
	
		case MARKOV_VALUE_AFFECT:                 // Restore div.value on Markov transition
			{
				auto p = alike.num, e = alike.num2;
				auto &value_t = species[p].markov_eqn_vari[e].value_t;
				for(auto k = 0u; k < li.size(); k++) value_t[li[k]] = vec[k];
			}
			break;
			
		case INDFAC_INT_AFFECT:      // Restore div.indfac_int on Markov transition
			{
				auto p = alike.num;
				species[p].likelihood_indfac_int_restore(vec);
			}
			break;
			
		case EXP_FE_AFFECT:  
			{
				emsg("Should not be here18");
				//auto p = alike.num, f = alike.num2;
				//species[p].set_exp_fe_restore(f,vec);
			}
			break;
			
		case MARKOV_LIKE_AFFECT:     // Updates the Markov liklihood
			{
				auto p = alike.num, e = alike.num2;
				for(auto k = 0u; k < li.size(); k++) species[p].Li_markov[e][li[k]] = vec[k];	
			}
			break;
			
		case LIKE_GENETIC_PROCESS_AFFECT:	case LIKE_GENETIC_OBS_AFFECT:
			break;
			
		case GENETIC_VALUE_AFFECT:
			{
				genetic_value.mut_rate = vec[0];
				genetic_value.seq_var = vec[1];
			}
			break;
			
			
		case IIF_W_AFFECT:
			recalculate_iif_w_undo(vec);
			break;
			
		case POPNUM_IND_W_AFFECT:
			recalculate_popnum_ind_w_undo(alike.num,vec);
			break;
			
		case AFFECT_MAX: break;
		}
		
		restore_timer[alike.type] += clock();
	}
	
	param_val.restore();
	pop_restore();
	back_init();
}


/// Adds a change to the state
void State::change_add(const vector <double> &vec)
{
	Change ch; ch.vec = vec; ch.num = UNSET;
	change.push_back(ch);
}

			
/// Adds a change to the state
void State::change_add(double num)
{
	Change ch; ch.num = num;
	change.push_back(ch);
}


/// Adds a change to the state
void State::change_add()
{
	Change ch; ch.num = UNSET;
	change.push_back(ch);
}


/// Sets up everything needed to represent the Markov likelihood
void State::likelihood_from_scratch()
{
	// Sets up non-markovian transitions
	for(auto p = 0u; p < nspecies; p++){ 
		if(model.species[p].type == INDIVIDUAL){
			auto &ssp = species[p];
			ssp.setup_nm_trans(popcomb_t);
			ssp.calculate_obs_trans_eqn_num();
		}
	}

	calculate_popnum_ind();

	// Initialises markov_eqn with value calculated and inffac_int set to zero
	for(auto p = 0u; p < species.size(); p++){
		auto &sp = model.species[p];
		auto &ssp = species[p];
		
		switch(sp.type){
		case INDIVIDUAL:
			ssp.calculate_N_unobs();
			
			ssp.set_event_observed();
	
			for(auto g = 0u; g < sp.ind_eff_group.size(); g++){
				ssp.calculate_omega(g);
			}
			
			ssp.likelihood_indfac_int();
			ssp.likelihood_ind_trans();
			break;
			
		case POPULATION:
			ssp.Li_markov_pop.clear();
			ssp.Li_markov_pop.resize(sp.tra_gl.size());
			for(auto tr = 0u; tr < sp.tra_gl.size(); tr++) ssp.Li_markov_pop[tr].resize(T,0);
			break;
		
		case DETERMINISTIC:
			break;
		}
		
		ssp.Li_init_cond = 0.0;
	}

	calculate_likelihood();

	set_inconsistent_ind();
	
	back_init();
}


/// Sets the value for inconsistent_ind
void State::set_inconsistent_ind()
{
 	for(auto p = 0u; p < species.size(); p++){
		const auto &sp = model.species[p];
		auto &ssp = species[p];
		ssp.inconsistent_ind = false;
		if(sp.type == INDIVIDUAL){
			for(auto i = 0u; i < sp.nindividual_in; i++){
				if(ssp.inconsistent(i)) ssp.inconsistent_ind = true;
			}
		}
	}
}


/// Generates a particle from the state
Particle State::generate_particle(unsigned int s, unsigned int chain, bool store_state, bool dir_fl)
{
	Particle part;
	part.s = s; part.chain = chain;

	part.param_val_prop = model.get_param_val_prop(param_val);

	part.param_val_tvreparam = model.get_param_val_tvreparam(param_val);

	part.param_val_dynamic = model.get_param_val_dynamic(param_val);

	part.like = like;

	auto tt_switch_on = false;

	if(dir_fl){
		part.dir_out = derive_calculate(store_state);

		if(model.trans_tree_output && trans_tree_on == false){
			tt_switch_on = true;
			setup_transtree(true);
		}
	}
	
	for(auto p = 0u; p < species.size(); p++){
		const auto &sp = model.species[p];
		auto &ssp = species[p];
		ParticleSpecies part_sp;
		part_sp.init_cond_val = ssp.init_cond_val;

		if(store_state){
			part_sp.trans_num = ssp.trans_num;

			part_sp.individual = ssp.individual;

			part_sp.inter_data = ssp.inter_data;

			if(sp.type != DETERMINISTIC){
				if(cum_diag && (model.mode == INF || model.mode == EXT)){
					ssp.calc_trans_diag(part_sp,popcomb_t);
				}
			}

			//ssp.get_rate_warning(part_sp);
		}

		part_sp.nindividual = ssp.individual.size();
		
		part.species.push_back(part_sp);
	}

	//auto tt_fl = false; 
	//if(dir_fl && (model.trans_tree || model.trans_tree_output)) tt_fl = true;
	auto tt_fl = trans_tree_on;
	
	if(tt_fl && store_state){ 
		part.inf_origin = genetic_value.inf_origin;
		part.inf_node = genetic_value.inf_node;
		part.maximise_gen_obs = genetic_value.maximise_gen_obs;
	}

	const auto &gd = model.genetic_data;
	
	if(tt_fl){    // Outputs trans_tree statistics
		auto &tts = part.trans_tree_stats;
		const auto &gv = genetic_value;
		tts.N_mut_tree = 0u;
		tts.N_mut_origin = 0u;
		
		if(gd.on){
			for(const auto &in : gv.inf_node){
				for(const auto &iev : in.inf_ev){
					tts.N_mut_tree += iev.mut_num;
				}
			}
			
			for(const auto &o : gv.inf_origin){
				tts.N_mut_origin += o.mut_num;
			}
		}
		
		tts.t_root = LARGE;
		for(const auto &in : gv.inf_node){
			if(in.tdiv_start < tts.t_root) tts.t_root = in.tdiv_start;
		}	
		tts.t_root = model.calc_t(tts.t_root);
		
		if(gd.waifw_on) tts.IPA = get_infector_prediction_accuracy();
		
		tts.N_origin = gv.inf_origin.size();
		tts.N_inf = gv.inf_node.size();
		tts.N_unobs = gv.nobs_not_infected;
		
		tts.genetic_obs_expected = calc_genetic_obs_expected();
		tts.genetic_obs_reached = false;
		if(like.genetic_obs > tts.genetic_obs_expected) tts.genetic_obs_reached = true;
	}
	
	if(tt_switch_on) remove_trans_tree();

	return part;
}


/// Removes transmission tree (after outputting)
void State::remove_trans_tree()
{   	 
	if(trans_tree_on != true) emsg("Trans tree should be on");
	
	trans_tree_on = false;

	for(auto p = 0u; p < species.size(); p++){
		const auto &sp = model.species[p];
		if(sp.trans_tree_output) species[p].remove_trans_tree();
	}	
	
	auto &gv = genetic_value;
	gv.mut_rate = UNSET;
	gv.seq_var = UNSET;
	gv.nobs_not_infected = UNSET;
	gv.obs_node_ref.clear();
	gv.inf_origin.clear();
	gv.gen_dif.clear();
	gv.inf_node.clear();
}


/// Generates a state from a particle 
void State::set_particle(const Particle &part)
{
	param_val = model.get_param_val(part);

	like = part.like;

	for(auto p = 0u; p < species.size(); p++){
		auto &ssp = species[p];
		const auto &part_sp = part.species[p];
		ssp.init_cond_val = part_sp.init_cond_val;
		ssp.trans_num = part_sp.trans_num;
		ssp.individual = part_sp.individual;
		
		//if(ssp.type == POPULATION || ssp.type == DETERMINISTIC) ssp.set_cpop_st();
	}

	if(model.genetic_data.on){
		genetic_value.inf_origin = part.inf_origin;
		genetic_value.inf_node = part.inf_node;
		genetic_value.maximise_gen_obs = part.maximise_gen_obs; 
	}

	//model.precalc_eqn.calculate(model.spec_precalc_all,param_val,false);
	
	regenerate(T,true,true);
	
	likelihood_from_scratch(); 
}


/// Regenerates popnum_t, popcomb_t (and cpop_st for POPULATION and DETERMINISTIC) from transitions
void State::regenerate(unsigned int ti_end, bool calc_markov, bool calc_precalc, bool include_derive)
{
	calculate_popcombw_value(include_derive);
	
	for(auto &ssp : species){
		ssp.set_event_change_div();
	}

	for(auto ti = 0u; ti < ti_end; ti++){
		update_quantities(ti,0,calc_markov,calc_precalc,include_derive);
		
		for(auto &ssp : species) ssp.regenerate_t(ti,include_derive);
	}
	dpop_clear();
	
	if(calc_markov){
		for(auto p = 0u; p < nspecies; p++){
			auto &ssp = species[p];
			if(ssp.type != INDIVIDUAL) ssp.set_tnum_mean(ti_end);
		}
	}
}


/// Calculate the prior probability of the initial condition
vector <double> State::prior_init_cond(double &like_ch)
{
	vector <double> store;

	const auto &precalc = param_val.precalc;

	if(model.mode == SIM) return store;
	
	store.push_back(like.init_cond_prior);
	
	auto prior = 0.0;
	for(auto p = 0u; p < model.species.size(); p++){
		const auto &sp = model.species[p];
		auto &ssp = species[p];
		
		if(sp.init_cond.type == INIT_POP_DIST){	
			const auto &ic = sp.init_cond;
			const auto &icv = ssp.init_cond_val;
	
			auto foc_cl = ic.focal_cl;

			if(foc_cl == UNSET){
				prior += prior_probability(icv.N_total,ic.pop_prior,precalc,model.eqn);
	
				prior += dirichlet_probability(icv.frac,ic.alpha);
			}
			else{                                        // A focal classification is set
				const auto &claa = sp.cla[foc_cl];
				for(auto c = 0u; c < claa.ncomp; c++){
					prior += prior_probability(icv.N_focal[c],ic.comp_prior[c],precalc,model.eqn);
				}
				
				for(auto cl = 0u; cl < sp.ncla; cl++){
					if(cl != foc_cl){
						prior += dirichlet_probability(icv.frac_focal[cl],ic.alpha_focal[cl]);
					}
				}
			}
		}
	}
	
	like_ch += prior-like.init_cond_prior;
	
	return store;
}


/// Updates the individual sampler (used to sample either the compartment of entry or insertion of source events
void State::update_individual_sampler()
{
	timer[UPDATE_SAMPLER_TIMER] -= clock();
	
	for(auto p = 0u; p < model.nspecies; p++){ 
		const auto &sp = model.species[p];
		if(sp.type == INDIVIDUAL){
			auto &ssp = species[p];
			ssp.source_sampler.update(sp.nindividual_obs,ssp.individual,ssp.markov_eqn_vari,sp.contains_source); // Optimises individual sampler
			
			ssp.update_rate_mean(popcomb_t);
		}
	}
	
	timer[UPDATE_SAMPLER_TIMER] += clock();
}


/// Updates populations numbers in the initial value of popnum_t and popcomb_t based on a change in the initial conditions
void State::update_pop_t_init(unsigned int p, vector <unsigned int> cnum_i, vector <unsigned int> cnum_f)
{
	const auto &sp = model.species[p];
	
	for(auto c = 0u; c < sp.comp_gl.size(); c++){
		double d = double(cnum_f[c])-double(cnum_i[c]);
		if(d != 0){
			for(const auto &pr : sp.comp_gl[c].pop_ref){
				auto po = pr.po;
				const auto &te = model.pop[po].term[pr.index]; if(te.c != c) emsg("c wrong");
				popnum_t[0][po] += d*te.w;
			}
		}
	}
}


/// Initialises a way to restore system back to before individual changes
void State::back_init()
{
	back_pop.clear();
	for(auto &ssp : species){
		ssp.back.clear();
		ssp.back_ind.clear();
	}
}


/// Restores the state to the orignal
void State::restore_back()
{
	for(auto &ssp : species) ssp.restore_back();
	
	for(const auto &bp : back_pop){
		switch(bp.type){
		case POP_NUM_T:
			change_pop_t(bp.i,bp.j,bp.k,-bp.value);
			break;
		case PREF_ST:
			species[bp.i].individual[bp.j].ev[bp.k].ind_inf_from.pref = bp.value;
			break;
		case PO_ST:
			species[bp.i].individual[bp.j].ev[bp.k].ind_inf_from.po = bp.value;
			break;
		}
	}

	param_val.restore();
	back_init();
}


/// Gets param_val_prop from a full parameter vector (i.e. removes reparam)
vector <double> State::get_param_val_prop() const
{
	return model.get_param_val_prop(param_val);
}


/// Gets the estimated rate for a transition
vector <double> State::get_trans_rate_est_para(const vector <unsigned int> &list, unsigned int p, unsigned int tr) const
{
	const auto &tra = model.species[p].tra_gl[tr];
	const auto &eq = model.eqn[tra.dist_param[0].eq_ref];
	const auto &precalc = param_val.precalc;
	
	vector <double> vec;
	
	if(eq.lin.on) vec = eq.calculate_linear_list(list,popcomb_t,precalc);
	else{
		const vector < vector < vector <double> > > derive_val;		
		vec = eq.calculate_para(eq.calcu,list,popcomb_t,precalc,derive_val);
	}
	
	switch(tra.type){
	case EXP_RATE: case EXP_RATE_NM: break;	
	case EXP_MEAN:
	case EXP_MEAN_NM: case GAMMA: case ERLANG: case LOG_NORMAL: 
	case PERIOD: case WEIBULL:
		for(auto &va : vec) va = 1.0/(TINY+va);
		break;
	default: emsg("Problem calculating rate"); break;
	}
	
	return vec;
}
	
			
/*
/// Gets transition rates  
vector < vector <double> > State::get_population_rates(unsigned int p) const
{
	const auto &sp = model.species[p];

	vector < vector <double> > rate;
	rate.resize(sp.tra_gl.size());
	for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
		rate[tr].resize(T);
		
		const auto &tra = sp.tra_gl[tr];
		const auto &eq = model.eqn[tra.dist_param[0].eq_ref];
		if(sp.type == INDIVIDUAL && eq.pop_ref.size() == 0){
			for(auto ti = 0u; ti < T; ti++){		
				rate[tr][ti] = 0;
			}
		}
		else{
			if(eq.time_vari){
				auto list = seq_vec(T);
				rate[tr] = get_trans_rate_est_para(list,p,tr);
			}
			else{
				auto list = seq_vec(1);
				auto va = get_trans_rate_est_para(list,p,tr);
				for(auto ti = 0u; ti < T; ti++) rate[tr][ti] = va[0];
			}
		}
	}
	
	return rate;
}
*/


/// Calculates the individuals which are associated with a population
vector < vector <Poss> > State::calculate_pop_ind() const 
{
	vector < vector <Poss> > pop_ind;
	
	auto p = 0u; while(p < nspecies && model.species[p].trans_tree == false) p++;
	if(p == nspecies) return pop_ind;
	
	//pop_ind.resize(model.pop.size());
	pop_ind.resize(model.npop);
	
	for(auto p = 0u; p < nspecies; p++){
		const auto &ssp = species[p];
		if(ssp.type == INDIVIDUAL){
			const auto &sp = model.species[p];
			for(auto i = 0u; i < ssp.individual.size(); i++){
				const auto &ind = ssp.individual[i];
				
				auto c = ssp.ind_sim_c[i];
				if(c != UNSET){
					for(const auto &pr : sp.comp_gl[c].pop_ref){
						const auto &po = model.pop[pr.po];	
						if(po.term[pr.index].c != c) emsg("Problem c");
					
						auto num = 1.0; 
						if(po.ind_variation){
							for(auto ie : po.ind_eff_mult) num *= ind.exp_ie[ie];
							for(auto fe : po.fix_eff_mult) num *= ind.exp_fe[fe];
						}
				
						Poss poss; poss.i = i; poss.weight = po.term[pr.index].w*num;
						pop_ind[pr.po].push_back(poss);
					}
				}
			}
		}
	}
	
	return pop_ind;
}


/// Calculates the individuals which are associated with a population for all time
vector < vector < vector <Poss> > > State::calculate_pop_ind_total() const 
{
	vector < vector < vector <Poss> > > pop_ind;
	
	pop_ind.resize(T);
	for(auto ti = 0u; ti < T; ti++){
		//pop_ind[ti].resize(model.pop.size());
		pop_ind[ti].resize(model.npop);
	}
	
	for(auto p = 0u; p < nspecies; p++){
		const auto &ssp = species[p];
		if(ssp.type == INDIVIDUAL){
			const auto &sp = model.species[p];
			for(auto i = 0u; i < ssp.individual.size(); i++){
				const auto &ind = ssp.individual[i];
				
				auto c = UNSET;
				auto ti = 0u;
				for(auto e = 0u; e <= ind.ev.size(); e++){
					double t;
					if(e < ind.ev.size()) t = ind.ev[e].tdiv;
					else t = T;
					
					if(c != UNSET){
						auto ti_start = ti;
						for(const auto &pr : sp.comp_gl[c].pop_ref){
							const auto &po = model.pop[pr.po];	
							if(po.term[pr.index].c != c) emsg("Problem c2");
						
							auto num = 1.0; 
							if(po.ind_variation){
								for(auto ie : po.ind_eff_mult) num *= ind.exp_ie[ie];
								for(auto fe : po.fix_eff_mult) num *= ind.exp_fe[fe];
							}
					
							Poss poss; poss.i = i; poss.weight = po.term[pr.index].w*num;
							
							ti = ti_start;
							while(ti < t){
								pop_ind[ti][pr.po].push_back(poss);
								ti++;
							}
						}
					}
					while(ti < t){
						ti++;
					}
					
					if(e < ind.ev.size()) c = ind.ev[e].c_after;
				}
			}
		}
	}
	
	if(false){
		for(auto ti = 0u; ti < T; ti++){
			for(const auto &pi : pop_ind[ti]){
				cout << model.calc_t(ti) << " " << pi.size() << " pop" << endl;
				
				for(auto poss : pi){
					cout << poss.i << " "<< poss.weight << "  iw" << endl;
				}
			}
		}
		emsg("output pos");
	}
	
	return pop_ind;
}


/// Calculates pop from cpop
vector <double> State::calculate_popcomb(unsigned int ti, bool include_derive) const
{
	const auto &popnum = popnum_t[ti];
	
	auto imax = model.npopcomb; if(include_derive) imax = model.popcomb.size();
	
	vector <double> popcomb_value(imax);
	
	for(auto i = 0u; i < imax; i++){            // Calculates population based on cpop
		const auto &po_co = model.popcomb[i].ele;
	
		auto sum = 0.0;
		for(const auto &pc : po_co){
			auto pop = popnum[pc.po]; if(pop < 0) pop = 0;
			sum += pop*popcombw_value[pc.wref];
		}
		
		popcomb_value[i] = sum;
	}
		
	return popcomb_value;
}


/// Calculates pop from cpop
vector <double> State::calculate_popnum(bool include_derive) const
{
	//vector <double> popnum(model.pop.size(),0);
	auto N = model.npop; if(include_derive) N = model.pop.size();
	vector <double> popnum(N,0);
	
	//for(auto i = 0u; i < model.pop.size(); i++){            // Calculates population based on cpop
	for(auto i = 0u; i < N; i++){            // Calculates population based on cpop
		const auto &po = model.pop[i];
		const auto &ssp = species[po.p];
		if(ssp.type == POPULATION || ssp.type == DETERMINISTIC){
			auto sum = 0.0;
			for(auto &te : po.term) sum += ssp.cpop[te.c]*te.w;
			popnum[i] = sum;
		}
	}

	for(auto p = 0u; p < nspecies; p++){
		const auto &ssp = species[p];
		if(ssp.type == INDIVIDUAL){
			const auto &sp = model.species[p];
			for(auto i = 0u; i < ssp.individual.size(); i++){
				const auto &ind = ssp.individual[i];
				
				auto c = ssp.ind_sim_c[i];
				if(c != UNSET){
					for(const auto &pr : sp.comp_gl[c].pop_ref) add_popnum(c,popnum,ind,pr);
					
					if(include_derive){
						for(const auto &pr : sp.comp_gl[c].pop_ref_derive) add_popnum(c,popnum,ind,pr);
					}
				}
			}
		}
	}
		
	return popnum;
}


/// Adds a contribution to popnum
void State::add_popnum(unsigned int c, vector <double> &popnum, const Individual &ind, const PopRef &pr) const 
{
	const auto &po = model.pop[pr.po];

	auto num = 1.0; 
	for(auto ie : po.ind_eff_mult) num *= ind.exp_ie[ie];
	for(auto fe : po.fix_eff_mult) num *= ind.exp_fe[fe];
		
	if(po.term[pr.index].c != c) emsg("Problem cadd");
	popnum[pr.po] += po.term[pr.index].w*num;
}


/// Recalculates popnum_t for populations identified by list and individuals in ssp 
// Used only for diagnostics
vector < vector <double> > State::calculate_popnum_t(unsigned int ti_end)
{
	vector < vector <double> > popnum_t;

	if(ti_end == UNSET) ti_end = T;
	for(auto ti = 0u; ti < ti_end; ti++){
		for(auto p = 0u; p < nspecies; p++){
			auto &ssp = species[p];
			switch(ssp.type){
			case INDIVIDUAL: ssp.set_ind_sim_c(ti); break;
			case POPULATION: case DETERMINISTIC: ssp.cpop = ssp.cpop_st[ti]; break;
			}
		}

		popnum_t.push_back(calculate_popnum());	
	}
	
	return popnum_t;
}


/// Recalculates popcomb_t (used only for diagnostics)
vector < vector <double> > State::calculate_popcomb_t(unsigned int ti_end)
{
	vector < vector <double> > popcomb_t;

	if(ti_end == UNSET) ti_end = T;
	for(auto ti = 0u; ti < ti_end; ti++){
		popcomb_t.push_back(calculate_popcomb(ti));
	}
	
	return popcomb_t;
}


/// Recalculates popnum_t for populations identified by list and individuals in ssp 
void State::recalculate_population(const vector <unsigned int> &list)
{
	if(model.npop == 0) return;
	
	for(auto po : list){
		for(auto t = 0u; t < T; t++){
			popnum_t[t][po] = 0;
		}
	}
	
	// This map shows which populations need to be recalulated
	//vector <bool> map(model.pop.size(),false); for(auto k : list) map[k] = true;
	vector <bool> map(model.npop,false); for(auto k : list) map[k] = true;
	
	// This stores individual factors for different populations
	//vector <double> inffac(model.pop.size(),UNSET);	
	vector <double> inffac(model.npop,UNSET);	

	for(auto p = 0u; p < nspecies; p++){
		const auto &ssp = species[p];
		if(ssp.type == INDIVIDUAL){
			const auto &sp = model.species[p];
		
			// Goes through each individual and works out how pop is updated				
			for(const auto &ind : ssp.individual){
				auto ti = 0u;
		
				vector <unsigned int> indfac_calc;
		
				auto c = UNSET;
				for(auto e = 0u; e <= ind.ev.size(); e++){
					double t;
					if(e < ind.ev.size()) t = ind.ev[e].tdiv;
					else t = T;
						
					while(ti < t){
						if(c != UNSET){						
							for(const auto &pr : sp.comp_gl[c].pop_ref){
								auto k = pr.po;
								if(map[k] == true){
									auto num = inffac[k];
									if(inffac[k] == UNSET){
										const auto &po = model.pop[k];
										
										num = 1.0; 
										for(auto ie : po.ind_eff_mult) num *= ind.exp_ie[ie];
										for(auto fe : po.fix_eff_mult) num *= ind.exp_fe[fe];
							
										indfac_calc.push_back(k);
										inffac[k] = num;
									}
								
									popnum_t[ti][k] += num; 
								}
							}
						}
						ti++;			
					}
					
					if(e < ind.ev.size()) c = ind.ev[e].c_after;
				}
				
				if(ti != T) emsg("Problem with ti");
				
				for(auto k : indfac_calc) inffac[k] = UNSET;
			}
		}
	}
	
	/*
	// Works out change in popcomb
	auto i = 0u;
	for(auto po : list){
		for(const auto &pcr : model.pop[po].popcomb_ref){
			auto w = popcombw_value[pcr.wref];
			auto pc = pcr.pcref;
			for(auto ti = 0u; ti < T; ti++){
				auto dp = popnum_t[ti][po]-store[i]; i++;
				popcomb_t[ti][pc] += dp*w;
			}
		}
	}
	*/
}


/// Recalculates the population combinations
void State::recalculate_popcomb(const vector <unsigned int> &popcomb_affect)
{
	if(true){ // A faster method when populations do not change frequently
		// Makes a list of populations
		vector <unsigned int> polist;
		
		for(auto pc : popcomb_affect){	
			map_popcomb[pc] = true;
			for(const auto &el : model.popcomb[pc].ele){
				auto po = el.po;
				if(map_pop[po] == false){ map_pop[po] = true; polist.push_back(po);}
			}	
		}
		
		// Zeros values
		for(auto ti = 0u; ti < T; ti++){
			auto &popcomb = popcomb_t[ti];
			for(auto pc : popcomb_affect) popcomb[pc] = 0;
		}

		// Gets difference between successive time points
		for(auto po : polist){
			vector <unsigned int> pc_list;
			vector <double> w_list;
			for(auto &pcr : model.pop[po].popcomb_ref){
				auto pc = pcr.pcref;
				if(map_popcomb[pc]){
					pc_list.push_back(pc);
					w_list.push_back(popcombw_value[pcr.wref]);
				}
			}
			auto N = pc_list.size();
			
			auto po1 = popnum_t[0][po];
			if(po1 < 0) po1 = 0;
			
			for(auto i = 0u; i < N; i++){
				popcomb_t[0][pc_list[i]] += w_list[i]*po1;
			}
					
			for(auto ti = 1u; ti < T; ti++){
				auto po2 = popnum_t[ti][po];
				if(po2 < 0) po2 = 0;
			
				auto d = po2-po1;
				if(d != 0){
					for(auto i = 0u; i < N; i++){
						popcomb_t[ti][pc_list[i]] += w_list[i]*d;
					}
				}
				
				po1 = po2;
			} 
		}
	
		// Sums up over time
		for(auto ti = 1u; ti < T; ti++){
			auto &popcomb1 = popcomb_t[ti];
			auto &popcomb2 = popcomb_t[ti-1];
			for(auto pc : popcomb_affect) popcomb1[pc] += popcomb2[pc];
		}
		
		// Zeros maps
		for(auto pc : popcomb_affect) map_popcomb[pc] = false;
		for(auto po : polist) map_pop[po] = false;
	}
	else{
		for(auto pc : popcomb_affect){
			const auto &po_co = model.popcomb[pc].ele;
			
			for(auto ti = 0u; ti < T; ti++){
				const auto &popnum = popnum_t[ti];
				
				auto sum = 0.0;
				for(const auto &pc : po_co){
					auto pop = popnum[pc.po]; if(pop < 0) pop = 0;
					sum += pop*popcombw_value[pc.wref];
				}
				
				popcomb_t[ti][pc] = sum;
			}
		}
	}
}


/// If transmission tree this sets ind_inf_from for individual events
void State::set_ind_inf_from(const vector <string> &ind_key)
{
	if(!model.trans_tree && !model.trans_tree_output) return;
	
	auto N = ind_key.size();
	vector <IndRef> ind_ref(N);
	for(auto i = 0u; i < N; i++) ind_ref[i].p = UNSET;
	
	Hash hash;
	for(auto i = 0u; i < N; i++) hash.add(i,ind_key[i]);
	
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &ssp = species[p];
		for(auto i = 0u; i < ssp.individual.size(); i++){
			const auto &ind = ssp.individual[i];
			auto k = hash.find(ind.name);
			if(k == UNSET) emsg("Could not find ind");
			
			ind_ref[k].p = p; ind_ref[k].i = i; 
		}			
	}
	
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp =  model.species[p];
		auto &ssp = species[p];
		for(auto &ind : ssp.individual){
			for(auto &ev : ind.ev){
				auto &iif = ev.ind_inf_from;
				if(iif.p == FIND_IIF){
					if(iif.i == UNSET) emsg("Should not be unset");
					const auto &ir = ind_ref[iif.i];
					iif.p = ir.p; iif.i = ir.i;
					
					if(!set_iif(ir.p,iif.i,0,iif,ev.tdiv,ev,sp)){
						emsg("Could not set iif");
					}
				}
			}
		}
	}		
	
	//print_iif();
}


/// Sets individual effects based on sample values
void State::set_ie_from_samp(const IEstore &ie_store)
{
	if(model.mode != PPC && model.mode != DATA_SIM) return;
	
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		auto &ssp = species[p];
		const auto &iess = ie_store.species[p];
		const auto &indeff = sp.ind_effect;
		for(auto i = 0u; i < sp.ind_eff_group.size(); i++){
			const auto &ieg = sp.ind_eff_group[i];
			const auto &iegs = ssp.ind_eff_group_sampler[i];
			
			if(ieg.ppc_resample == false || model.mode == DATA_SIM){
				if(iess.on == false){
					run_error("Cannot get values for individual effect group '"+ieg.name+"'. Perhaps this needs to be sampled?");				
				}
			
				const auto &hash = iess.hash;
				for(auto &ind : ssp.individual){
					auto r = hash.find(ind.name);
					
					auto fl = false;
					if(r == UNSET) fl = true;
					else{
						for(const auto &li : ieg.list){
							auto e = li.index;
							const auto &ie = indeff[e];
							auto var = iegs.omega[ie.num][ie.num];
							auto num = iess.ie_value[r][e];
				
							if(num == UNSET) fl = true;
							else ind.ie[e] = 0.5*var+log(num);
						}
					}
					
					if(fl){
						run_error("Cannot get value for '"+ind.name+"' for individual effect group '"+ieg.name+"'. Perhaps this needs to be sampled?");
					}
				}
			}
		}
	}
}


/// Sets IEs from data (set-ind-effect-sim)
void State::set_ie_from_data()
{
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		if(sp.set_IE_exist){
			auto &ssp = species[p];
			for(auto i = 0u; i < sp.individual.size(); i++){
				const auto &indd = sp.individual[i];
				for(auto e = 0u; e < indd.set_IE.size(); e++){
					if(indd.set_IE[e] != UNSET) ssp.set_IE_ie(i,e);
				}
			}
		}
	}
}

	
/// Finalises individual effects
void State::ie_finalise()
{	
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		if(sp.type == INDIVIDUAL){
			auto &ssp = species[p];
		
			for(auto &ind : ssp.individual){		
				for(auto i = 0u; i < sp.ind_effect.size(); i++){
					if(ind.ie[i] == UNSET) emsg("Should be set1");
				}
				ssp.set_exp_ie(ind);
			}
		}
	}
}


/// Calculate an equation (used in data sim)
double State::calculate(const EquationInfo &ei, unsigned int ti) const
{
	return model.eqn[ei.eq_ref].calculate(ti,popcomb_t[ti],param_val.precalc);					
}


/// Calculates weights used in population combinations
void State::calculate_popcombw_value(bool include_derive)
{
	auto imax = model.npopcombw; if(include_derive) imax = model.popcombw.size(); 
	if(popcombw_value.size() != imax) popcombw_value.resize(imax);
	
	if(include_derive){
		for(auto i = 0u; i < imax; i++) popcombw_value[i] = popcombw_calc(i);
	}
	else{
		for(auto i : model.popcombw_not_const){
			popcombw_value[i] = popcombw_calc(i);
		}
	}
	
	if(false){
		for(auto va : popcombw_value) cout << va << endl;
		emsg("popcombw_value");
	}
}


/// Caluculates popcalc weight
double State::popcombw_calc(unsigned int i)
{
	const auto &pcw = model.popcombw[i];
	
	const auto &it = pcw.it; 
	switch(it.type){
	case NUMERIC: return model.constant.value[it.num]; 
	case ONE: return 1;
	case ZERO: return 0;
	case REG_PRECALC: return param_val.precalc[it.num];
	default: emsg("popcombw not recognised"+tstr(it.type)); break;	
	}
	return UNSET;
}


/// Updates popcombw
void State::mbp_update_initial_state(const vector <unsigned int> &mbp_popcombw_affect, vector <PopcombWStore> &popcombw_store)
{
	for(auto i : mbp_popcombw_affect){
		auto &val = popcombw_value[i];
		PopcombWStore pcw; pcw.i = i; pcw.value = val;
		popcombw_store.push_back(pcw);
		
		val = popcombw_calc(i);
	}
	
	popcomb_t[0] = calculate_popcomb(0);
}		


/// Used to recalculate popcombw and popcomb
void State::pop_recalc(const PopChangeInfo &pop_change_info)
{
	auto &store = popcomb_store;
	const auto &omega_affect = pop_change_info.omega_affect;
	const auto &exp_fe_ref = pop_change_info.exp_fe_ref;
	const auto &exp_ie_ref = pop_change_info.exp_ie_ref;
	const auto &pop_affect = pop_change_info.pop_affect;
	const auto &popcombw_affect = pop_change_info.popcombw_affect;
	const auto &popcomb_affect = pop_change_info.popcomb_affect;
	
	// Store popnum_t
	if(pop_affect.size() > 0){
		store.push_back(POPNUM_STORE);
		
		store.push_back(pop_affect.size());
		for(auto po : pop_affect){
			store.push_back(po);
		}
		
		for(auto ti = 0u; ti < T; ti++){
			const auto &popnum = popnum_t[ti];
			for(auto po : pop_affect){
				store.push_back(popnum[po]);
			}
		}		
	}
	
	// Store popcombw
	if(popcombw_affect.size() > 0){
		store.push_back(POPCOMBW_STORE);
		
		store.push_back(popcombw_affect.size());
		for(auto i : popcombw_affect){
			auto &val = popcombw_value[i];
			store.push_back(i);
			store.push_back(val);
			val = popcombw_calc(i);
		}
	}
	
	// Store popcomb_t
	if(popcomb_affect.size() > 0){
		store.push_back(POPCOMB_STORE);
		
		store.push_back(popcomb_affect.size());
		for(auto pc : popcomb_affect){
			store.push_back(pc);
		}
	
		for(auto ti = 0u; ti < T; ti++){
			const auto &popcomb = popcomb_t[ti];
			for(auto pc : popcomb_affect){
				store.push_back(popcomb[pc]);
			}
		}			
	}
	
	// Stores exp_fe
	if(exp_fe_ref.size() > 0){
		store.push_back(EXP_FE_STORE);
		
		store.push_back(exp_fe_ref.size()); 
		for(const auto &fer : exp_fe_ref){
			unsigned int p = fer.p, f = fer.f;
			store.push_back(p);
			store.push_back(f);
			for(const auto &ind : species[p].individual){
				store.push_back(ind.exp_fe[f]);
			}
		}
	}
	
	// Store exp_ie 
	if(exp_ie_ref.size() > 0){
		store.push_back(EXP_IE_STORE);
		
		store.push_back(exp_ie_ref.size());
		for(const auto &fer : exp_ie_ref){
			unsigned int p = fer.p, e = fer.e;
			store.push_back(p);
			store.push_back(e);
			for(const auto &ind : species[p].individual){
				store.push_back(ind.exp_ie[e]);
			}
		}
	}
	
	// Store omega
	if(omega_affect.size() > 0){
		store.push_back(OMEGA_STORE);
		
		store.push_back(omega_affect.size());
		for(const auto &omr : omega_affect){	
			unsigned int p = omr.p, g = omr.g;
			store.push_back(p);
			store.push_back(g);
			
			const auto &iegs = species[p].ind_eff_group_sampler[g];
			auto N = iegs.omega.size();
		
			for(auto j = 0u; j < N; j++){
				for(auto i = 0u; i < N; i++){	
					store.push_back(iegs.omega[j][i]);
					store.push_back(iegs.omega_Z[j][i]);
					store.push_back(iegs.omega_inv[j][i]);
				}
			}
		}
	}
	
	// Recalculates quantities
	
	for(const auto &omr : omega_affect) species[omr.p].calculate_omega(omr.g);
	
	for(const auto &fer : exp_fe_ref) species[fer.p].set_exp_fe(fer.f);
	
	for(const auto &fer : exp_ie_ref) species[fer.p].recalculate_exp_ie(fer.e);
	
	recalculate_population(pop_affect);
	
	recalculate_popcomb(popcomb_affect);
}


/// Used to recalculate popcombw and popcomb
void State::pop_restore()
{
	const auto &store = popcomb_store;
	
	if(store.size() == 0) return;
	
	auto k = 0u;
	auto kmax = store.size();
	
	while(k < kmax){
		auto type = (StoreType)store[k]; k++;
		switch(type){
		case POPNUM_STORE:	// Restore popnum_t
			{
				auto P = store[k]; k++; 
				vector <unsigned int> pop_affect;
				for(auto j = 0u; j < P; j++){
					pop_affect.push_back(store[k]); k++;
				}
				
				for(auto ti = 0u; ti < T; ti++){
					auto &popnum = popnum_t[ti];
					for(auto po : pop_affect){
						popnum[po] = store[k]; k++;
					}
				}		
			}
			break;
				
		case POPCOMBW_STORE:	// Restore popcombw
			{
				auto N = store[k]; k++;
				for(auto j = 0u; j < N; j++){
					auto i = store[k]; k++;
					auto val = store[k]; k++;
					popcombw_value[i] = val;
				}
			}
			break;

		case POPCOMB_STORE: // Restore popcomb_t
			{
				auto M = store[k]; k++;
				vector <unsigned int> popcomb_affect;
				for(auto j = 0u; j < M; j++){
					auto i = store[k]; k++;
					popcomb_affect.push_back(i);
				}
				
				for(auto ti = 0u; ti < T; ti++){
					auto &popcomb = popcomb_t[ti];
					for(auto j = 0u; j < M; j++){
						popcomb[popcomb_affect[j]] = store[k]; k++;
					}
				}		
			}
			break;
	
		case EXP_FE_STORE: // Restore exp_fe
			{
				auto FE = store[k]; k++;
				for(auto j = 0u; j < FE; j++){
					auto p = store[k]; k++;
					auto f = store[k]; k++;
					for(auto &ind : species[p].individual){
						ind.exp_fe[f] = store[k]; k++;
					}
				}
			}
			break;
			
		case EXP_IE_STORE: // Restore exp_ie
			{
				auto IE = store[k]; k++;
				for(auto j = 0u; j < IE; j++){
					auto p = store[k]; k++;
					auto e = store[k]; k++;
					for(auto &ind : species[p].individual){
						ind.exp_ie[e] = store[k]; k++;
					}
				}
			}
			break;
			
		case OMEGA_STORE: // Restore omega
			{
				auto NO = store[k]; k++;
				for(auto j = 0u; j < NO; j++){
					auto p = store[k]; k++;
					auto g = store[k]; k++;
						
					auto &iegs = species[p].ind_eff_group_sampler[g];
					auto N = iegs.omega.size();
				
					for(auto j = 0u; j < N; j++){
						for(auto i = 0u; i < N; i++){	
							iegs.omega[j][i] = store[k]; k++;
							iegs.omega_Z[j][i] = store[k]; k++;
							iegs.omega_inv[j][i] = store[k]; k++;
						}
					}
				}
			}
			break;
	
		case IE_STORE: 	// Restore ie
			{
				auto p_prop = store[k]; k++; 
				auto ie_prop = store[k]; k++; 
					
				auto &ssp = species[p_prop];
				for(auto &ind : ssp.individual){
					ind.ie[ie_prop] = store[k]; k++; 
				}
			}
			break;
			
		case IE_COVAR_STORE: // Restore IE for covariance change
			{
				auto p_prop = store[k]; k++; 
				auto E = store[k]; k++; 
			
				vector <unsigned int> index;
				for(auto e = 0u; e < E; e++){
					index.push_back(store[k]); k++;
				}
	
				auto &ssp = species[p_prop];
				for(auto i = 0u; i < ssp.individual.size(); i++){
					auto &ie = ssp.individual[i].ie;
				
					for(auto e = 0u; e < E; e++){
						ie[index[e]] = store[k]; k++;
					}
				}			
			}				
			break;
		}
	}
	
	if(k != kmax){
		stringstream ss;
		ss << "store problem " << k << " " << kmax << " values:";
		for(auto st : store) ss << st << ",";
		add_alg_warn(ss.str());
		//emsg("store problem");
	}
	popcomb_store.clear();
}


/// Works out the fraction of individuals outside the 95% credible intervcal
double State::frac_outside_CI()
{
	//vector < vector <unsigned int> > cpd, vector < vector <double> > en; 
	ParticleSpecies ps;
	
	auto fsum = 0.0, nfsum = 0.0;
	for(auto p = 0u; p < species.size(); p++){
		if(model.species[p].type == INDIVIDUAL){
			ParticleSpecies ps; // This empty and not calculated
			fsum += species[p].ind_trans_stats(ps,popcomb_t,true);
			//species[p].frac_outside_CI(popcomb_t);
			nfsum++;
		}
	}
	
	return fsum/nfsum;
}


/// Gets the change in likelihood
Like State::get_like_ch(const Like &like_st) const
{
	Like like_ch;
	like_ch.init_cond = like.init_cond - like_st.init_cond;
	like_ch.init_cond_prior = like.init_cond_prior - like_st.init_cond_prior;
	like_ch.obs = like.obs - like_st.obs;
	like_ch.prior = like.prior - like_st.prior;
	like_ch.prior_bounded = like.prior_bounded - like_st.prior_bounded;
	like_ch.spline_prior = like.spline_prior - like_st.spline_prior;
	like_ch.dist = like.dist - like_st.dist;
	like_ch.markov = like.markov - like_st.markov;
	like_ch.nm_trans = like.nm_trans - like_st.nm_trans;
	like_ch.genetic_process = like.genetic_process - like_st.genetic_process;
	like_ch.genetic_obs = like.genetic_obs - like_st.genetic_obs;
	like_ch.ie = like.ie - like_st.ie;
	
	return like_ch;
}


/// Determines if the epidemic has undergone extiction
bool State::extinction_criterion(const ExtinctInfo &ei) const
{
	// Works out the transition
	auto p_sel = UNSET;
	auto cl_sel = UNSET;
	auto tr_sel = UNSET;
	
	auto ci = ei.comp_i;
	auto cf = ei.comp_f;
	for(auto p = 0u; p < model.species.size(); p++){
		const auto &sp = model.species[p];
		
		for(auto cl = 0u; cl < sp.cla.size(); cl++){
			const auto &claa = sp.cla[cl];
			
			for(auto tr = 0u; tr < claa.tra.size(); tr++){
				const auto &tra = claa.tra[tr];
				if(tra.i != UNSET && claa.comp[tra.i].name == ci){
					if(tra.f != UNSET && claa.comp[tra.f].name == cf){
						p_sel = p; cl_sel = cl; tr_sel = tr;
					}
				}
			}
		}
	}
	
	if(p_sel == UNSET){
		run_error("In the specification file, the 'stop-extinction' transition '"+ei.trans+"' is not recognised");
	}

	const auto &sp = model.species[p_sel];
	const auto &ssp = species[p_sel];

	// Works out which transitions to count 
	vector <bool> tra_map(sp.tra_gl.size(),false);
	vector <unsigned int> tra_list;
	
	for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
		const auto &tra = sp.tra_gl[tr];
		if(tra.cl == cl_sel && tra.tr == tr_sel){
			tra_map[tr] = true;
			tra_list.push_back(tr);
		}
	}

	auto num = 0u;
	switch(sp.type){
	case INDIVIDUAL:
		for(const auto &ind : ssp.individual){
			for(const auto &ev: ind.ev){
				switch(ev.type){
				case NM_TRANS_EV: case M_TRANS_EV:
					if(tra_map[ev.tr_gl]) num++;
					break;
					
				default: break;
				}
			}				
		}
		break;

	case POPULATION:
		for(auto tr : tra_list){
			for(auto ti = 0u; ti < T; ti++){
				num += ssp.trans_num[tr][ti];
			}
		}
		break;
		
	case DETERMINISTIC:
		run_error("A deterministic species does not require a 'stop-extiction' definition");
		break;
	}

	if(num <= ei.min_trans) return true;
	
	return false;
}

