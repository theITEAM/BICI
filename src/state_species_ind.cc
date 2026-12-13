// This deals with individual-based updates when performing simulation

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

	
/// Updates the individuals in the system (using a modified Gillespie algorithm)
void StateSpecies::update_individual_based(unsigned int ti, const vector < vector <double> > &popcomb_t)
{
	sort_trig_event(ti);

	auto i_trig = 0u;                            // This indexes potential trigger events
	
	const auto &node = sp.tra_markov_tree.node;
	
	auto &tri_ev = trig_div[ti].ev;
	
	double t = ti;
	double tnext = ti+1;
	do{		
		double dtdiv;
		auto R = 0.0; if(nnode > 0) R = tra_markov_tree_rate[nnode-1];

		if(R > -TINY && R < TINY) dtdiv = LARGE;
		else{
			if(R < 0){		
				emsg("Negative rate2"+tstr(R));
			}
			auto ra = ran(); if(ra == 0) ra = TINY;
			dtdiv = -log(ra)/R;
		}
		
		auto tf = t + dtdiv;
		
		if(i_trig < tri_ev.size() && tf > tri_ev[i_trig].tdiv){ // Trigger event
			const auto &trig = tri_ev[i_trig];
			tf = trig.tdiv;
			auto i = trig.i;
			
			switch(trig.type){
			case FORCED_TRANS_SIM_EV:
				{
					const auto &ft = sp.forced_trans[trig.i];
					
					auto i = ft.i;
					auto c = ind_sim_c[i];
					if(c != UNSET){
						auto trg = sp.trg_from_tr_func(c,ft.cl,ft.tr); // Converts from tr to trg [cgl][cl][tr]
						if(trg != UNSET){ 	
							// Works out rate
							auto rate = get_tra_rate(tf,trg);
							if(rate == 0){
								run_error("A forced transtion has no probability of happening. You might want to add a small external force of infection.");
							}
					
							IndTraRef itr; itr.i = i; itr.tr_gl = trg;	
							update_ind_trans(tf,itr,popcomb_t);
						}
					}
				}	
				break;
				
			case INTERVENTION_SIM_EV:
				implement_test_and_cull(trig.i,trig.tdiv,popcomb_t);
				break;
			
			case ENTER_SIM_EV:
				{
					IndInfFrom iif;
					if(sp.comp_gl[trig.c].infected == true) iif.p = ENTER_INF;
					add_event(ENTER_EV,i,UNSET,UNSET,UNSET,trig.c,tf,iif);	
					update_ind_c(i,tf,UNSET,popcomb_t);
				}
				break;
				
			case LEAVE_SIM_EV:
				update_ind_remove(i,tf);
				break;
			
			case MOVE_EV:
				update_ind_move(i,tf,trig.c,trig.trg,popcomb_t); 
				break;
				
			case M_TRANS_SIM_EV:
				emsg("Should not have event");
				break;
			
			case NM_TRANS_SIM_EV:
				{
					IndTraRef itr; itr.i = trig.i; itr.tr_gl = trig.trg;	
					update_ind_trans(tf,itr,popcomb_t);
				}
				break;
				
			case DATA_TRANS_SIM_EV:
				{
					auto ty = trig.type;
					vector <SimTrigEvent> trig_vec;
					trig_vec.push_back(trig);
					
					while(i_trig+1 < tri_ev.size() && tri_ev[i_trig+1].tdiv == tf && 
					      tri_ev[i_trig+1].type == ty && tri_ev[i_trig+1].i == i){
						i_trig++;
						trig_vec.push_back(tri_ev[i_trig]);
					}
				
					add_data_event(i,tf,trig_vec,popcomb_t);
				}
				break;
				
			case SOURCE_SIM_EV:
				{
					IndTraRef itr; itr.i = trig.i; itr.tr_gl = trig.trg;	
					update_ind_trans(tf,itr,popcomb_t);
				}
				break;
			}
			i_trig++;
		}
		else{ 														   				    // Markovian event
			if(tf > tnext){
				return;
			}
		
			auto num = ran()*R;
		
			auto e = nnode-1;                             // Randomly selects a transition
			
			auto emax = sp.ntranode;
			while(e >= emax){
				auto &no = node[e];
				
				if(no.child.size() == 1) e = no.child[0];
				else{
					if(no.child.size() != 2) emsg("prob");
					auto val0 = tra_markov_tree_rate[no.child[0]];
					auto val1 = tra_markov_tree_rate[no.child[1]]; 
					if(num > val0+val1 || num < -TINY) emsg("Not in range");
					
					if(num < val0) e = no.child[0];
					else{ e = no.child[1]; num -= val0;}
				}
			}
			
			auto tr = node[e].tra_gl;
			if(tr == UNSET) emsg("Transition is unset");
			
			const auto &trg = sp.tra_gl[tr];
		
			// Randomly selects an individual
			if(trg.i == UNSET){ // Individual entering
				auto i = individual.size();
				IndTraRef itr; itr.i = i; itr.tr_gl = tr;
				
				add_individual(UNOBSERVED_IND);
				update_ind_trans(tf,itr,popcomb_t);
			}
			else{
				const auto &tri = tra_ind[tr];
					
				auto i = UNSET;
				
				const auto &me = sp.markov_eqn[trg.markov_eqn_ref];
					
				if(me.ind_variation == false){              // Randomly selects an individual
					const auto &sec = tri.section[TRA_IND_SEC_OFFSET];
					if(dif(sec.indfac_sum,tri.indfac_sum,dif_thresh)) emsg("indfac Should be the same");
					
					auto N = sec.ind_tra.size();
					if(N == 0) emsg("N is zero");
				
					i = sec.ind_tra[(unsigned int)(ran()*N)].i;
				}	
				else{			// Selects weighted by individual factor
					const auto &section = tri.section;
					
					// First samples section
					auto sum = 0.0; 
					vector <double> sum_st;
					for(auto i = 0u; i < TRA_IND_SECTION; i++){
						sum += section[i].indfac_sum;
						sum_st.push_back(sum);
					}
					
					if(dif(sum,tri.indfac_sum,dif_thresh)) emsg("Should be the same");
					
					if(sum == 0) emsg("zero problem");
					auto z = ran()*sum;
					
					auto s = 0u; while(s < TRA_IND_SECTION && z > sum_st[s]) s++;
					if(s == TRA_IND_SECTION) emsg("erro select");
				
					// Then samples within section using rejection sampling
					const auto &sec = section[s];
					auto max = sec.max;
					
					auto N = sec.ind_tra.size();
					if(N == 0) emsg("N is zero");
					while(true){
						auto j = (unsigned int)(ran()*N);
						if(max*ran() <= sec.ind_tra[j].indfac){
							i = sec.ind_tra[j].i;
							break;
						}
					}
					
				}
			
				IndTraRef itr; itr.i = i; itr.tr_gl = tr;
		
				update_ind_trans(tf,itr,popcomb_t);
			}
		}
		
		if(slow_check) check(ti,popcomb_t);
		
		t = tf;
	}while(true);

	timer[CHECK] -= clock();	
	if(slow_check) check(T,popcomb_t);
	timer[CHECK] += clock();	
}

						
/// Allows events or not
// Under interence this allows initial simulate state to lie close to data
bool StateSpecies::allow_event(double t, const IndTraRef &itr) const
{
	if(!(mode == INF || mode == EXT)) return true;
	
	auto trg = itr.tr_gl;
	
	auto ti = get_ti(t);
	
	if(false){
		for(auto e : sp.obs_trans_eqn_ref[trg][ti]){
			cout << obs_trans_eqn_value[e][ti] << " " ;
		}
		cout << " hh" << endl;
	}

	auto prob_ac = exp(trans_logprob_notobs(trg,ti));

	// Don't allow event if sink and still trigger events
	const auto &tr = sp.tra_gl[trg];
	
	if((mode == INF || mode == EXT) && tr.variety == SINK_TRANS && itr.i < sp.individual.size() && t < sp.individual[itr.i].tdivmax){
		return false;
	}
	
	if(ran() < prob_ac) return true;
	
	return false;
}


/// Implements a test-and-cull policy
void StateSpecies::implement_test_and_cull(unsigned int index, double tdiv, const vector < vector <double> > &popcomb_t)
{
	const auto &inter = sp.intervention[index]; 
	auto ti = get_ti(tdiv);
	auto cl = inter.cl;
	const auto &Sec = inter.Se_comp;
	const auto &Spe = inter.Sp;
	auto frac = calculate(inter.frac_eqn,ti,popcomb_t);
	
	if(frac < 0 || frac > 1){
		auto eq_te = eqn[inter.frac_eqn.eq_ref].te_raw;
		if(frac < 0) run_error("The observation fraction equation '"+eq_te+"' became negative"); 
		if(frac > 1) run_error("The observation fraction equation '"+eq_te+"' became greater than one"); 
	}
	
	auto pos = inter.diag_pos;
	auto neg = inter.diag_neg;
	auto dt = inter.time_gap/model.details.dt;
	
	auto Sp = calculate(Spe,ti,popcomb_t);
	
	const auto &claa = sp.cla[cl];
	vector <double> Se;
	for(auto ci = 0u; ci < claa.comp.size(); ci++){
		if(Sec[ci].on) Se.push_back(calculate(Sec[ci].Se,ti,popcomb_t));
		else Se.push_back(UNSET);
	}
	
	for(auto i = 0u; i < individual.size(); i++){
		auto c = ind_sim_c[i];
		
		if(c != UNSET){
			const auto &cgl = sp.comp_gl[c];
			auto ci = cgl.cla_comp[cl];

			auto res = 0u;
			
			if(ran() < frac){				
				if(Sec[ci].on){
					if(ran() < Se[ci]) res = 1; else res = 0;
				}
				else{
					if(ran() < Sp) res = 0; else res = 1;
				}
			}
			else{
				res = UNSET;
			}
			
			vector <double> row;
			row.push_back(i);
			row.push_back(model.calc_t(tdiv));
			row.push_back(res);
			inter_data[index].data.push_back(row);
		
			if(res == 1){
				SimTrigEvent trig;
				trig.type = LEAVE_SIM_EV;
				trig.i = i;
				trig.tdiv = tdiv+dt;
				trig.c = UNSET;
				trig.trg = UNSET;
				
				insert_trigger_event(trig);
			}
		}
	}
}


/// Adds data event to the individual time line
void StateSpecies::add_data_event(unsigned int i, double t, const vector <SimTrigEvent> &trig_vec, const vector < vector <double> > &popcomb_t)
{
	auto c = ind_sim_c[i];

	vector <DataTransPos> tra_pos;
	auto sum = 0.0;
	for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
		const auto &trg = sp.tra_gl[tr];

		if(trg.i == c && trg.ev_type == M_TRANS_EV){ 
			auto prob = 0.0;
		
			auto flag = false;
			double pr;
			for(auto k = 0u; k < trig_vec.size(); k++){			
				pr = like_trans_prob_obs(tr,sp.individual[i].obs[trig_vec[k].c]);				 
				if(pr == LI_WRONG) flag = true;
				else prob += pr;
			}
			
			if(flag == false){						
				auto val = exp(prob);
				sum += val;
				
				DataTransPos tp; tp.trg = tr; tp.prob = val; tp.probsum = sum; 
				tra_pos.push_back(tp);
			}
		}
	}

	if(sum > 0){
		auto z = ran()*sum;
		auto k = 0u; while(k < tra_pos.size() && z > tra_pos[k].probsum) k++;
		if(k == tra_pos.size()) emsg("tra_pos proble");
		
		IndTraRef itr; itr.i = i; itr.tr_gl = tra_pos[k].trg;
		update_ind_trans(t,itr,popcomb_t);
	}
}


/// Adds all the initial individuals to a given time point
void StateSpecies::activate_initial_state(double t, const vector < vector <double> > &popcomb_t)
{
	auto ti = get_ti(t);

	set_ind_sim_c(ti); // Sets the starting c for each individual

	const auto &popcomb = popcomb_t[ti];
	
	const auto &precalc = param_val.precalc;
	
	for(auto i = 0u; i < N; i++){
		auto &me = sp.markov_eqn[i];
		auto &me_vari = markov_eqn_vari[i];
		
		const auto &eq = eqn[me.eqn_ref]; 
		
		double value;
		if(me.rate){
			value = eq.calculate(0,popcomb,precalc);
		}
		else{
			auto mean = eq.calculate(0,popcomb,precalc);
			value = 1/mean;
		}
		
		me_vari.value = value;
	}

	if(sp.contains_source) set_tra_markov_tree_rate(ti);
	
	for(auto i = 0u; i < individual.size(); i++){
		if(ind_sim_c[i] != UNSET){
			update_ind_c(i,t,UNSET,popcomb_t);
		}
	}
}


/// Updates individual based on it entering compartment c
void StateSpecies::update_ind_c(unsigned int i, double t, unsigned int cl_trans, const vector < vector <double> > &popcomb_t)
{
	auto &ind = individual[i];
	if(ind.ev.size() == 0) emsg("Should have an event");
	
	auto c = ind_sim_c[i];

	if(c == UNSET) emsg("Should not be unset");
	cpop[c]++;
	
	const auto &co = sp.comp_gl[c];
		
	for(auto cl = 0u; cl < sp.ncla; cl++){
		const auto &tlg = co.tra_leave_group[cl];
		
		const auto &tref = tlg.tr_list;
		if(tref.size() > 0){
			if(tlg.markov){                               // If markov rates leaving a compartment
				for(auto tgl : tref){
					const auto &tr = sp.tra_gl[tgl];
					if(tr.ev_type != M_TRANS_EV) emsg("Should be exponential"); 
					if(tr.i != c) emsg("Problem with selected");
			
					add_markov_transition(i,tgl,t);
				}
			}
			else{
				if(cl == cl_trans || cl_trans == UNSET){
					auto flag = false;

					// Tries to insert a data event
					if(mode == INF || mode == EXT) flag = try_insert_data_trans_event(t,cl,i);
				
					if(flag == false){
						auto trig = get_nm_trig_event(t,i,c,cl,popcomb_t);
						
						auto t = trig.tdiv;
						if(t < T){
							IndTraRef itr; itr.i = trig.i; itr.tr_gl = trig.trg;	
							if(allow_event(t,itr)){
								insert_trigger_event(trig);
							}
						}
					}
				}
			}
		}
	}
}

				
/// Gets a trigger event for a NM transition
SimTrigEvent StateSpecies::get_nm_trig_event(double t, unsigned int i, unsigned int c, unsigned int cl, const vector < vector <double> > &popcomb_t)
{
	SimTrigEvent trig;
	
	auto &ind = individual[i];
	
	const auto &ev = ind.ev;
	
	if(ev.size() == 0) emsg("Should not be zero");
	
	auto e = ev.size()-1;
	
	auto t_begin = t;
	
	// If mid-way through NM trans then find origin (used for PPC)

	if(t_begin != ev[e].tdiv){
		while(e > 0){
			auto &eve = ev[e];
			if(eve.cl == cl && (eve.type == M_TRANS_EV || eve.type == NM_TRANS_EV)) break;
			e--;
		}
		t_begin = ev[e].tdiv;

		c = ev[e].c_after;
	}
	
	auto ti = get_ti(t_begin);
	const auto &popnum = popcomb_t[ti];
	
	const auto &tlg = sp.comp_gl[c].tra_leave_group[cl];
		
	unsigned int tgl;
	
	const auto &tref = tlg.tr_list;
	
	const auto &precalc = param_val.precalc;
	
	auto loop = 0u;
	do{
		if(tlg.branch == true){                         // If branching then select branch	
			if(tref.size() <= 1) emsg("Problem1");
			
			vector <double> sum_store;
			
			auto sum = 0.0;
			for(auto k = 0u; k < tref.size(); k++){
				const auto &trg = sp.tra_gl[tref[k]];
				
				auto eq_ref = trg.bp.eq_ref;
				double prob;
				if(eq_ref == UNSET){
					prob = 1.0;
					for(auto e : trg.bp_other_eq){
						prob -= eqn[e].calculate_indfac(ind,ti,popnum,precalc);
					}
				}
				else{
					prob = eqn[eq_ref].calculate_indfac(ind,ti,popnum,precalc);
				}
			
				if(prob < 0) prob = 0;
				if(prob > 1) prob = 1;
									
				sum += prob;
				sum_store.push_back(sum);
			}
			
			if(!tlg.all_branches && dif(sum,1,dif_thresh)){
				const auto &trg = sp.tra_gl[tref[0]];
				const auto &tr = sp.cla[trg.cl].tra[trg.tr];
				const auto &co = sp.cla[trg.cl].comp[tr.i];
				run_error("Branching probabilities leaving compartment '"+co.name+"' sum to greater than one");
			}
			
			auto z = sum*ran();
		
			auto k = 0u; while(k < tref.size() && z > sum_store[k]) k++;
			if(k == tref.size()) emsg("Sampling problem");
			
			tgl = tref[k];		
		}
		else{                                           // If just a single branch
			if(tref.size() > 1) emsg("Problem22");
			tgl = tref[0];
		}
		
		const auto &tr = sp.tra_gl[tgl];

		const auto &dp = tr.dist_param;		
			
		string warn;
		
		switch(tr.type){	
		case EXP_RATE: case EXP_MEAN: emsg("Should not be rate2"); break;
		
		case EXP_RATE_NM: 	
			{
				auto rate = eqn[dp[0].eq_ref].calculate_indfac(ind,ti,popnum,precalc);
				auto ts = t_begin+exp_rate_sample(rate*dt,warn);
				trig.type = NM_TRANS_SIM_EV; trig.i = i; trig.c = UNSET; trig.trg = tgl; trig.tdiv = ts;
			}
			break;
			
		case EXP_MEAN_NM: 	
			{
				auto mean = eqn[dp[0].eq_ref].calculate_indfac(ind,ti,popnum,precalc);
				auto ts = t_begin+exp_mean_sample(mean/dt,warn);
				trig.type = NM_TRANS_SIM_EV; trig.i = i; trig.c = UNSET; trig.trg = tgl; trig.tdiv = ts;
			}
			break;

		case GAMMA:
			{
				auto mean = eqn[dp[0].eq_ref].calculate_indfac(ind,ti,popnum,precalc);
				auto cv = eqn[dp[1].eq_ref].calculate_indfac(ind,ti,popnum,precalc);
		
				auto ts = t_begin+gamma_sample(mean/dt,cv,warn);
			
				trig.type = NM_TRANS_SIM_EV; trig.i = i; trig.c = UNSET; trig.trg = tgl; trig.tdiv = ts;
			}
			break;
		
		case ERLANG:
			{
				auto mean = eqn[dp[0].eq_ref].calculate_indfac(ind,ti,popnum,precalc);
				auto shape = eqn[dp[1].eq_ref].calculate_indfac(ind,ti,popnum,precalc);
				auto ts = t_begin+gamma_sample(mean/dt,sqrt(1.0/shape),warn);
					
				trig.type = NM_TRANS_SIM_EV; trig.i = i; trig.c = UNSET; trig.trg = tgl; trig.tdiv = ts;
			}
			break;

		case LOG_NORMAL:
			{
				auto mean = eqn[dp[0].eq_ref].calculate_indfac(ind,ti,popnum,precalc);
				auto cv = eqn[dp[1].eq_ref].calculate_indfac(ind,ti,popnum,precalc);
				auto ts = t_begin+lognormal_sample(mean/dt,cv,warn);

				trig.type = NM_TRANS_SIM_EV; trig.i = i; trig.c = UNSET; trig.trg = tgl; trig.tdiv = ts;
			}
			break;
			
		case WEIBULL:
			{
				auto scale = eqn[dp[0].eq_ref].calculate_indfac(ind,ti,popnum,precalc);
				auto shape = eqn[dp[1].eq_ref].calculate_indfac(ind,ti,popnum,precalc);
				auto ts = t_begin+weibull_sample(scale/dt,shape,warn);
		
				trig.type = NM_TRANS_SIM_EV; trig.i = i; trig.c = UNSET; trig.trg = tgl; trig.tdiv = ts;
			}
			break;
			
		case PERIOD:
			{
				auto time = eqn[dp[0].eq_ref].calculate_indfac(ind,ti,popnum,precalc);
				auto ts = t_begin+period_sample(time/dt,warn);
	
				trig.type = NM_TRANS_SIM_EV; trig.i = i; trig.c = UNSET; trig.trg = tgl; trig.tdiv = ts;
			}
			break;
		}	
	
		if(warn != "") sp.sampling_error(tgl,warn);
		
		loop++; 
		if(loop > SIM_TRY_MAX){
			stringstream ss; 
			ss << "Could not simulate from the system (transition '" << tr.name << "' on individual '" << ind.name << "' from time " << t_begin << " did not exceed " << t << " after " << SIM_TRY_MAX << " tries).";
			emsg(ss.str());
		}
	}while(trig.tdiv < t);
	
	return trig;
}


/// Tries to insert an event from the data into the time line 
bool StateSpecies::try_insert_data_trans_event(double t, unsigned int cl, unsigned int i)
{
	const auto &ind = individual[i];
	const auto &co = sp.comp_gl[ind_sim_c[i]];
	const auto &tlg = co.tra_leave_group[cl];
	const auto &tref = tlg.tr_list;
	
	if(i >= sp.nindividual_obs) return false;
	
	auto &obs = sp.individual[i].obs;

	auto m = 0u; while(m < obs.size() && obs[m].tdiv <= t) m++;
	
	while(m < obs.size() && !((obs[m].type == OBS_TRANS_EV || obs[m].type == OBS_SINK_EV) && obs[m].cl == cl)) m++;

	if(m == obs.size()) return false;

	if(ind.ev.size() == 0) emsg("e origin prob");

	auto t_event = obs[m].tdiv;
	
	vector <SimTrigEvent> trig_pos;
	
	vector <double> val_sum_store;
	
	auto val_sum = 0.0;
	for(auto k = 0u; k < tref.size(); k++){
		auto tgl = tref[k];
		auto val = get_trans_obs_prob(tgl,obs[m]);
		if(val > 0){
			val_sum += val;
			val_sum_store.push_back(val_sum);
						
			SimTrigEvent trig; 
			trig.type = NM_TRANS_SIM_EV; trig.i = i; trig.c = UNSET; trig.trg = tgl; trig.tdiv = t_event;
			trig_pos.push_back(trig);
		}
	}
	
	if(trig_pos.size() == 0) return false;
	
	if(trig_pos.size() != val_sum_store.size()) emsg("Wrong size");
		
	auto z = val_sum*ran();
	auto k = 0u; while(k < val_sum_store.size() && z > val_sum_store[k]) k++;

	const auto &trig = trig_pos[k];

	insert_trigger_event(trig);

	return true;
}


/// Adds an individual the markovian transition corresponding to a global transition
void StateSpecies::add_markov_transition(unsigned int i, unsigned int tgl, double t)
{
	auto &ind = individual[i];
	
	auto mef = sp.tra_gl[tgl].markov_eqn_ref;
	
	auto &me = sp.markov_eqn[mef];
	//auto &me_vari = markov_eqn_vari[mef];
	auto &tri = tra_ind[tgl];
	
	auto indfac = get_indfac(ind,me);
	
	auto s = get_section(indfac);
	auto &sec = tri.section[s];
	
	if(indfac > sec.max) sec.max = indfac;
	
	TransIndRef tir; 
	tir.tra_gl = tgl;
	tir.section = s;
	tir.index = sec.ind_tra.size(); 
	
	IndTransRef itr; itr.i = i; itr.index = ind.tra_ind_ref.size(); itr.indfac = indfac;

	ind.tra_ind_ref.push_back(tir);
	sec.ind_tra.push_back(itr);
	
	sec.indfac_sum += indfac;
	tri.indfac_sum += indfac;
	tri.nind++;
	
	const auto &me_vari = markov_eqn_vari[mef];
	
	auto ti = get_ti(t);
	
	update_tra_markov_tree_rate(tgl,me_vari.value*indfac*prob_event(tgl,ti));
}


/// Converts from a factor to a section
unsigned int StateSpecies::get_section(double fac) const 
{
	auto f = TRA_IND_SEC_OFFSET+log2(fac);
	if(f < 0) f = 0;
	if(f >= TRA_IND_SECTION) f = TRA_IND_SECTION-1;
	
	return (unsigned int) f;
}


/// Returns the probability of the event (based on observed transitions)
double StateSpecies::prob_event(unsigned int tgl, unsigned int ti) const
{
	if(mode != INF) return 1;
	
	return exp(trans_logprob_notobs(tgl,ti));
}


/// Updates tra_markov_tree_rate
void StateSpecies::update_tra_markov_tree_rate(unsigned int trg, double dif)
{
	const auto &node = sp.tra_markov_tree.node;
	auto e = sp.tra_gl[trg].tra_markov_tree_ref;
	
	do{
		auto va = tra_markov_tree_rate[e]+dif;
		//if(va > -TINY && va < TINY) va = 0;
		if(va < 0) va = 0;
		tra_markov_tree_rate[e] = va;
		e = node[e].parent;
	}while(e != UNSET);
}


/// Sets the values for markov_tree_rate
void StateSpecies::set_tra_markov_tree_rate(unsigned int ti)
{
	const auto &node = sp.tra_markov_tree.node;
	
	for(auto i = 0u; i < nnode; i++){
		const auto &no = node[i];
			
		if(i < sp.ntranode){
			auto tr = no.tra_gl;

			auto me = sp.tra_gl[tr].markov_eqn_ref;
			if(me == UNSET) emsg("Should not be me unset");
		
			tra_markov_tree_rate[i] = markov_eqn_vari[me].value*tra_ind[tr].indfac_sum*prob_event(tr,ti);
		}
		else{
			auto sum = 0.0; for(auto j : no.child) sum += tra_markov_tree_rate[j];
			tra_markov_tree_rate[i] = sum;
		}
	}
}


/// Inserts a future non-Markovian event
void StateSpecies::insert_trigger_event(const SimTrigEvent &trig)
{
	auto t = trig.tdiv;
		
	if(t < T){
		auto ti = get_ti(trig.tdiv);
		if(ti >= trig_div.size()) emsg("nm out of range8");
		auto &ev = trig_div[ti].ev;
		
		if(ti_sort == ti){  // If adding to present time segment then must do it in an ordered way
			auto k = 0u; while(k < ev.size() && t > ev[k].tdiv) k++;
			ev.insert(ev.begin()+k,trig);
		}
		else{               // If added to a later time segment ordering is done later
			ev.push_back(trig);
		}
	}
}


/*
/// Calculates indfac_sum on each Markov equation
void StateSpecies::calculate_indfac_sum()
{
	for(auto e = 0u; e < sp.markov_eqn.size(); e++){
		const auto &me = sp.markov_eqn[e];
		if(!me.source){
			markov_eqn_vari[e].indfac_sum = 0;
		}
	}
	
	for(auto i = 0u; i < individual.size(); i++){
		auto c = ind_sim_c[i];
		if(c != UNSET){
			
			for(const auto &tlg : sp.comp_gl[c].tra_leave_group){
				if(tlg.markov){
					for(auto tr : tlg.tr_list){
						auto e = sp.tra_gl[tr].markov_eqn_ref;
						const auto &me = sp.markov_eqn[e];
						markov_eqn_vari[e].indfac_sum += get_indfac(individual[i],me);
					}
				}
			}
		}
	}
}
*/


/// Recalculates Markov equation value
void StateSpecies::markov_eqn_recalc(unsigned int e, unsigned int ti, const vector <double> &popcomb)
{		
	const auto &precalc = param_val.precalc;
	auto &me = sp.markov_eqn[e];
	auto &me_vari = markov_eqn_vari[e];
	
	const auto &eq = eqn[me.eqn_ref]; 

	double value;
	
	if(me.rate){		
		//eq.print_calculation();
		value = eq.calculate(ti,popcomb,precalc);
		//value = eq.calculate(ti,popcomb,precalc);
		
		if(value == UNSET) emsg("PP");
		if(value < 0){
			if(value < -TINY){
				run_error("The transition rate determined by equation '"+eq.te_raw+"' has become negative");
			}
			value = 0;
		}
	}
	else{
		auto mean = eq.calculate(ti,popcomb,precalc);
		if(mean <= 0){
			if(mean < 0) run_error("The transition mean determined by equation '"+eq.te_raw+"' has become negative");
			if(mean == 0) run_error("The transition mean determined by equation '"+eq.te_raw+"' has become zero");
		}
		value = 1.0/mean;
	}
	
	me_vari.value = dt*value;
}


/// Copies values from markov value into dit
void StateSpecies::markov_vari_value_copy(unsigned int ti)
{
	for(auto e = 0u; e < sp.markov_eqn.size(); e++){
		auto &me_vari = markov_eqn_vari[e];
		auto &val_t = me_vari.value_t;
		if(ti < val_t.size()){
			val_t[ti] = me_vari.value;
		}
	}
}


/// Sets markov values under simualtion
void StateSpecies::update_markov_value(unsigned int ti, const vector <double> &popcomb)
{
	//timer[UP_MARKOV] -= clock();	
	const auto &precalc = param_val.precalc;
	double value;
	
	const auto &markov_eqn = sp.markov_eqn;
	for(auto e = 0u; e < markov_eqn.size(); e++){
		const auto &me = markov_eqn[e];
		auto &me_vari = markov_eqn_vari[e];
	
		auto mut = markov_update[e];
		mut = FULL_ME_UPDATE;
		
		if(mut != NO_ME_UPDATE){
			auto &eq = eqn[me.eqn_ref];
			
			if(eq.lin.on){
				value = eq.calculate_linear(ti,popcomb,precalc);
				
				if(false){
					auto val = eq.calculate(ti,popcomb,precalc);
					if(dif(val,value,TINY)) emsg("linear value wrong");
				}
			}
			else{
				if(mut == FULL_ME_UPDATE){
					value = eq.calculate_reg(ti,popcomb,precalc,me.calc_list_full,me_vari.reg_store);
				}
				else{
					value = eq.calculate_reg(ti,popcomb,precalc,me.calc_list_nopop,me_vari.reg_store);
				}
			}
			
			if(me.rate){		
				if(value < 0){
					if(value < -TINY){
						run_error("The transition rate determined by equation '"+eq.te_raw+"' has become negative");
					}
					value = 0;
				}
				me_vari.value = dt*value;
			}
			else{
				if(value <= 0){
					if(value < 0) run_error("The transition mean determined by equation '"+eq.te_raw+"' has become negative");
					if(value == 0) run_error("The transition mean determined by equation '"+eq.te_raw+"' has become zero");
				}
				me_vari.value = dt/value;
			}
		}
	}
	//timer[UP_MARKOV] += clock();	
	
	for(auto e = 0u; e < sp.markov_eqn.size(); e++){
		if(markov_eqn_vari[e].value < 0) emsg(" neg pr");
	}
	
	//for(auto e = 0u; e < sp.markov_eqn.size(); e++){
		//cout << e << " " << markov_eqn_vari[e].value << " " << eqn[sp.markov_eqn[e].eqn_ref].te_raw << "  me val" << endl;
	//}
	//emsg("hh");
	
	markov_vari_value_copy(ti);
	if(type == INDIVIDUAL) set_tra_markov_tree_rate(ti);
}


/// Used to order trigger events
bool Sim_Trig_ord(const SimTrigEvent &ev1, const SimTrigEvent &ev2)                      
{ 
	if(ev1.tdiv == ev2.tdiv){
		if(ev1.i == ev2.i) return ev1.i < ev2.i;
		return ev1.type < ev2.type;
	}
	return ev1.tdiv < ev2.tdiv; 
}


/// Sorts the triger events in the time division
void StateSpecies::sort_trig_event(unsigned int ti)
{
	ti_sort = ti;
	
	auto &tri_ev = trig_div[ti].ev;
	sort(tri_ev.begin(),tri_ev.end(),Sim_Trig_ord);
}


/*
/// Samples the infecting individual from those individuals which are infected
void StateSpecies::sample_infecting_ind(unsigned int i, double t, unsigned int tr_gl, IndInfFrom &inf_from, const vector < vector <double> > &popnum_t, const vector < vector <Poss> > &pop_ind) 
{
	const auto &tra = sp.tra_gl[tr_gl];
	if(tra.infection.type == TRANS_INFECTION){ 
		if((mode == INF || mode == EXT) && false){ inf_from = get_waifw(i,t); return;}
		
		const auto &me = sp.markov_eqn[tra.markov_eqn_ref];
		const auto &eq = eqn[me.eqn_ref];
		const auto &lin = eq.lin;
		
		if(!lin.on) emsg("Linearisation should be on");
		
		// First selects if infection comes from outside or from which population
		
		auto Npop = eq.pop_ref.size();
		
		auto j = UNSET;
		
		if(lin.multi_source){ // Samples from available sources (either populations of fro outside)		
			auto ti = get_ti(t);
			auto ss = eq.setup_source_sampler(ti,popnum_t[ti],param_val,popcombw_value);
	
			j = ss.sample_inf_source();
	
			if(slow_check) prob_trans_tree += ss.prob_inf_source(j);
		}
		else{
			if(testing){
				if(Npop > 1) emsg("Npop wrong");
				if(Npop == 1 && lin.no_pop_precalc.type != ZERO) emsg("Npop wrong");
			}
			j = 0;
		}
		
		if(j == Npop){
			if(false){
				cout << "OUTSIDE <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<" << endl;
			}
			inf_from.p = OUTSIDE_INF; 
			inf_from.i = UNSET;
			inf_from.pref = UNSET;
			inf_from.po = UNSET;
			inf_from.w = 1;
		}
		else{
			auto pr = eq.pop_ref[j];
			inf_from.p = model.pop[pr].p;
			
			auto pos = sample_possibility(pop_ind[pr]);		
			inf_from.i = pos.i;
			inf_from.pref = j;
			inf_from.po = pr;
			inf_from.w = pos.weight;
			
			if(slow_check) prob_trans_tree += sample_probability(inf_from.i,pop_ind[pr]);
		}
	}
}
*/


/// Gets waifw from a file created during simulation (for diagnostic purposes)
IndInfFrom StateSpecies::get_waifw(unsigned int i, double t) const 
{	
	ifstream fin("waifw.txt");

	vector < vector <double> > row;
	do{
		string line;
		getline(fin,line);
		
		if(line != ""){
			auto spl = split(line,',');
			vector <double> num;
			for(auto i = 0u; i < spl.size(); i++){
				num.push_back(number(spl[i]));
			}
			row.push_back(num);
		}
		
		if(fin.eof()) break;
	}while(true);
	
	auto j = 0u;
	while(j < row.size() && row[j][0] != i) j++;
	if(j == row.size()) emsg("could not find");
	
	IndInfFrom iif;
	iif.p = row[j][1];
	iif.i = row[j][2];
	iif.pref = row[j][3];
	
	auto dd = row[j][4] - t;
	if(dd*dd > 0.0001){
		cout << row[j][4] << " " << t << "compare time" << endl;
		emsg("error with time");
	}
	
	return iif;
}


/// Updates an individual with a transition
void StateSpecies::update_ind_trans(double t, const IndTraRef &itr, const vector < vector <double> > &popcomb_t)
{
	auto i = itr.i;
	
	if(ind_sim_c[i] == UNSET && individual[i].ev.size() != 0) return;

	auto tr_gl = itr.tr_gl;
	
	// Updates the individual compartment based on transition
	if(ind_sim_c[i] != sp.tra_gl[tr_gl].i){ // Case when intermediate event has occured
		tr_gl = sp.tr_trans(tr_gl,ind_sim_c[i]);
	}
	
	const auto &tr = sp.tra_gl[tr_gl];	
	
	auto type = NM_TRANS_EV; if(tr.markov_eqn_ref != UNSET) type = M_TRANS_EV;
	
	if(ind_sim_c[i] != UNSET) cpop[ind_sim_c[i]]--;
	
	add_event(type,i,tr_gl,UNSET,UNSET,tr.f,t,IndInfFrom());
	
	remove_markov_trans(i,t);
	
	// Updates individual based on new compartment
	if(ind_sim_c[i] != UNSET){
		auto cl = tr.cl; if(tr.variety == SOURCE_TRANS) cl = UNSET;
		update_ind_c(i,t,cl,popcomb_t);
	}
}


// Removes all current markov transitions for an individual
void StateSpecies::remove_markov_trans(unsigned int i, double t)
{
	auto ti = get_ti(t);
	
	auto &ind = individual[i];
	for(const auto &tir : ind.tra_ind_ref){
		auto trg = tir.tra_gl;
		auto &tri = tra_ind[trg];
		auto &sec = tri.section[tir.section];
		
		auto &ind_tra = sec.ind_tra;
		auto k = tir.index;
		const auto &itr = ind_tra[k];
		
		auto indfac = itr.indfac;
	
		auto recalc_max = false;
		if(sec.max == indfac) recalc_max = true;
		
		auto &sec_if = sec.indfac_sum;
		auto &tri_if = tri.indfac_sum;
		auto &nind = tri.nind;
		
		sec_if -= indfac; 
		tri_if -= indfac;
		nind--;	
		
		const auto &me_vari = markov_eqn_vari[sp.tra_gl[trg].markov_eqn_ref];
	
		update_tra_markov_tree_rate(trg,-me_vari.value*indfac*prob_event(trg,ti));
		
		if(k+1 < ind_tra.size()){
			ind_tra[k] = ind_tra[ind_tra.size()-1];
			
			const auto &it = ind_tra[k];
			individual[it.i].tra_ind_ref[it.index].index = k;
		}
		ind_tra.pop_back();
		
		if(ind_tra.size() == 0){ // indfac_sum in section down to zero
			if(sec_if < -SMALL || sec_if > SMALL) emsg("indfac not zero1"); 
			sec_if = 0;
		}
		
		if(nind == 0){           // indfac_sum for entire transition down to zero
			if(tri_if < -SMALL || tri_if > SMALL) emsg("indfac not zero2"); 
			tri_if = 0;
		}
		
		if(recalc_max){
			auto max = 0.0;
			for(const auto &itr : sec.ind_tra){
				if(itr.indfac > max) max = itr.indfac;
			}
			sec.max = max;
		}
	}
	ind.tra_ind_ref.clear();
}


/// Removes an individual from the system
void StateSpecies::update_ind_remove(unsigned int i, double t)
{
	if(ind_sim_c[i] != UNSET){
		cpop[ind_sim_c[i]]--;
	
		add_event(LEAVE_EV,i,UNSET,UNSET,UNSET,UNSET,t,IndInfFrom());
	
		remove_markov_trans(i,t);
	}
}


/// Moves an individual to a particular compartment in a given classification
void StateSpecies::update_ind_move(unsigned int i, double t, unsigned int c_comp, unsigned int cl, const vector < vector <double> > &popcomb_t)
{
	int c = ind_sim_c[i];
	if(c == UNSET) return;
	
	cpop[c]--;
	
	auto cnew = sp.update_c_comp(c,cl,c_comp);
	
	IndInfFrom iif;
	if(sp.comp_gl[c].infected == false && sp.comp_gl[cnew].infected == true){
		iif.p = ENTER_INF;
	}
	
	add_event(MOVE_EV,i,UNSET,c_comp,cl,cnew,t,iif);	

	remove_markov_trans(i,t);
	
	update_ind_c(i,t,cl,popcomb_t);
}
		
				
Event StateSpecies::get_event(EventType type, unsigned int i, unsigned int tr_gl, unsigned int move_c, unsigned int cl, unsigned int c_after, double t, const IndInfFrom &inf_from)
{
	if(tr_gl != UNSET) cl = sp.tra_gl[tr_gl].cl;
	
	Event e; 
	e.type = type;
	e.tr_gl = tr_gl;
	e.move_c = move_c;
	e.cl = cl;
	e.c_after = c_after;
	e.tdiv = t;
	e.inf_node_ref = UNSET;
	e.ind_inf_from = inf_from;
	
	e.observed = false;
	
	switch(type){
	case ENTER_EV: case LEAVE_EV: case MOVE_EV: e.observed = true; break;
	default: break;
	}
	
	if((mode == INF || mode == EXT) && i < sp.nindividual_in){
		for(const auto &ob : sp.individual[i].obs){
			switch(ob.type){
			case OBS_TRANS_EV: case OBS_SOURCE_EV: case OBS_SINK_EV: 
				if(cl == ob.cl && ob.tdiv == t) e.observed = true;
				break;
			default: break;
			}
		}			
	}
	
	return e;
}
				
/// Adds event individual timeline
void StateSpecies::add_event(EventType type, unsigned int i, unsigned int tr_gl, unsigned int move_c, unsigned int cl, unsigned int c_after, double t, const IndInfFrom &inf_from)
{
	{
		auto c = ind_sim_c[i];
		if(c != UNSET){
			update_dpop_ind(c,-1,i,false);
		}
	}
	
	auto &ind = individual[i];
	auto &ev = ind.ev;
	
	auto e = get_event(type,i,tr_gl,move_c,cl,c_after,t,inf_from);
	
	ev.push_back(e);

	if(mode == INF || mode == EXT){
		if(type == M_TRANS_EV || type == NM_TRANS_EV){
			auto iobs = i;
			if(iobs >= sp.nindividual_obs) iobs = sp.nindividual_obs;
			const auto &obs_data = sp.individual[iobs].obs;
			
			double temp;
			alter_obs_trans_eqn(tr_gl,t,1,e.observed,obs_data,temp);
		}
	}
	
	ind_sim_c[i] = c_after;

	if(t != 0 && c_after != UNSET){
		update_dpop_ind(c_after,1,i,false);
	}
}


/// Adds an individual to the state
unsigned int StateSpecies::add_individual(IndType ind_type, string name)
{
	if(ind_type == UNOBSERVED_IND){
		if(name != "") emsg("Name should not be set");
		
		auto i = individual.size();
		
		name = sp.name+"-"+unobserved_str;
		if(mode == SIM) name = "Sim-"+sp.name+"-Ind-"+to_string(i+1);
		else{
			if(sp.trans_tree){
				if(unused_name.size() > 0){
					name = unused_name[unused_name.size()-1];
					unused_name.pop_back();
				}
				else{
					name = "Unobs-"+sp.name+"-Ind-"+to_string(i+1);
				}
			}
		}
	}
	
	Individual ind;
	ind.incomp_ref.resize(sp.ncla);
	ind.type = ind_type;
	ind.name = name;
	ind.ie = sample_ie();
	
	set_exp_ie(ind);
	
	auto i = individual.size();
	
	if(i < sp.nindividual_in) ind.init_c_set = sp.individual[i].init_c_set;
	else ind.init_c_set = false;
  
	switch(ind_type){
	case UNOBSERVED_IND:
		if(sp.fix_effect.size() > 0) run_error("Cannot have fixed affects with unobserved individuals");
		break;
		
	case OBSERVED_IND:
		for(auto f = 0u; f < sp.fix_effect.size(); f++){
			const auto &fe = sp.fix_effect[f];
			const auto &X = fe.X_vector;
			
			if(i >= X.ind_list.size()) run_error("Individual '"+name+"' does not have a design matrix X specified for fixed effect '"+fe.name+"'");
			
			if(X.ind_list[i] != name) emsg("Names do not agree");
			ind.X.push_back(X.value[i]);
			ind.exp_fe.push_back(UNSET);
		}
		break;
	}
	
	//hash_individual.add(individual.size(),ind.name);
	individual.push_back(ind);
	
	ind_sim_c.push_back(UNSET);

	if(individual.size() > model.details.individual_max){
		run_error("Maximum number of "+tstr(model.details.individual_max)+" individuals reached");
	}
	
	return i;
}


/// Removes an unused individual
void StateSpecies::remove_individual(unsigned int i, vector <InfNode> &inf_node)
{
	auto &ind = individual[i];
	//hash_individual.remove(ind.name);
	
	unused_name.push_back(ind.name);
	
	if(ind.ev.size() != 0){
		emsg("removed ind has events");
	}
	
	auto imax = individual.size()-1;
	if(i < imax){
		ind = individual[imax];
		for(const auto &ev : ind.ev){
			switch(ev.type){
			case M_TRANS_EV:
				markov_eqn_vari[ev.m].div[ev.ti].ind_trans[ev.index].i = i;
				
				if(sp.trans_tree){
					auto n = ev.inf_node_ref;
					if(n != UNSET){
						inf_node[n].i = i;
					}						
				}
				break;
				
			case NM_TRANS_EV:
				nm_trans_ev_ref[ev.m][ev.ti][ev.index].i = i;
				break;
				
			default: break;
			}
		}
		
		if(sp.nm_flag){
			for(const auto &ir : ind.incomp_ref){
				if(ir.on){
					nm_trans_incomp_ref[ir.n][ir.ti][ir.index] = i; 
				}
			}
		}
		
		individual[imax].ev.resize(0);
	}
	
	individual.pop_back();
}


/// Calculates the number of unobserved entering
void StateSpecies::calculate_N_unobs()
{
	const auto &ic = sp.init_cond;
	if(ic.type != INIT_POP_DIST) return;
	auto &icv = init_cond_val;

	auto foc_cl = ic.focal_cl;	
	if(foc_cl == UNSET){
		icv.N_total_unobs = 0;
	}
	else{
		auto C = sp.cla[foc_cl].ncomp;
		icv.N_focal_unobs.resize(C);
		for(auto c = 0u; c < C; c++) icv.N_focal_unobs[c] = 0;
	}
	
	for(auto i = sp.nindividual_obs; i < individual.size(); i++){
		const auto &ind = individual[i];
		if(ind.ev.size() > 0){
			if(ind.ev[0].type == ENTER_EV && ind.ev[0].tdiv == 0){
				if(foc_cl == UNSET) icv.N_total_unobs++;
				else{
					auto c = ind.ev[0].c_after;
					icv.N_focal_unobs[sp.comp_gl[c].cla_comp[foc_cl]]++;
				}
			}
		}
	}
}
