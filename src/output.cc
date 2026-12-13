// This file contains output functions

#include <string>
#include <sstream>
#include <iostream>
#include <fstream>
#include <cmath>
#include <sys/stat.h>
#include <algorithm> 
#include <iomanip>
 
using namespace std;

#include "output.hh"
#include "utils.hh"
#include "lzw.hh"
#include "matrix.hh"

/// Initialises the output 
Output::Output(const Model &model, Mpi &mpi, bool sup_) : model(model), mpi(mpi)
{
	sup = sup_;
};


/// Initialises outputs
void Output::init(const Input &input)
{
	timer.resize(OUTTIMER_MAX); for(auto &ti : timer) ti = 0;
	
	datadir = input.datadir;
	diagdir = "";	sampledir = ""; sampledir_rel = "";

	if(input.datadir != ""){
		switch(model.mode){
		case SIM: sampledir_rel = "output-sim"; break;
		case INF: case EXT: sampledir_rel = "output-inf"; break;
		case PPC: sampledir_rel = "output-post-sim"; break;
		case DATA_SIM: case DATA_SHOW: case DATA_DEL: case DATA_CLEAR: 
		case COMPRESS: case DECOMPRESS: sampledir_rel = "output-sim"; break;
		default: emsg("Option not recognised"); break;
		}
		
		sampledir = input.datadir+"/"+sampledir_rel;
		ensure_directory(sampledir);  
		
		if(model.mode == INF || model.mode == EXT){
			diagdir = sampledir+"/diagnostic";
			ensure_directory(diagdir);                  // Creates the diagnostics directory
		}
		
		//if(op()) start_progess_file(diagdir+"/progress.txt");
	}
	
	if(op()){
		for(auto i = 0u; i < input.lines_raw.size(); i++){
			LinesRaw lr; lr.st = input.lines_raw[i]; lr.li = i;
			lines_raw.push_back(lr);
		}
			
		auto i = 0u;
		while(i < lines_raw.size())
		{
			auto st = trim(lines_raw[i].st);
			
			auto spl = split(st,' ');
			auto command = spl[0];
			
			auto flag = false;
			
			if(begin_str(st,"# PROCESSED USING")) flag = true;

			if(command == "param-sim" || command == "state-sim" || command == "warning-sim" || st == OUT_SIM_BANNER){
				if(model.mode == SIM) flag = true;
			}
			
			if(command == "param-inf" || command == "param-stats-inf" || command == "pred-acc-inf" || command == "state-inf" || 
			   command == "diagnostics-inf" || 
				 command == "trans-diag-inf" || command == "warning-inf" || st == OUT_INF_BANNER){
				if(model.mode == INF || model.mode == EXT){
					flag = true;
				}
			}
			
			if(command == "generation-inf" || command == "proposal-inf"){
				if(model.mode == INF) flag = true;
			}
			
			if(command == "param-post-sim" || command == "state-post-sim" || command == "warning-post-sim" || st == OUT_POST_SIM_BANNER){
				if(model.mode == INF || model.mode == PPC || model.mode == EXT) flag = true;
			}
	
			if(flag == true) erase_command(i);
			else i++;
		}
		
		while(lines_raw.size() > 0 && lines_raw[lines_raw.size()-1].st == ""){
			lines_raw.erase(lines_raw.begin()+lines_raw.size()-1); 
		}
		
		remove_double_space();
		remove_double_space();
	
		lines_raw.push_back(new_lr(""));
		
		switch(model.mode){
		case SIM: lines_raw.push_back(new_lr(OUT_SIM_BANNER)); break;
		case INF: case EXT: lines_raw.push_back(new_lr(OUT_INF_BANNER)); break;
		case PPC: lines_raw.push_back(new_lr(OUT_POST_SIM_BANNER)); break;
		case DATA_SIM: case DATA_SHOW: case DATA_DEL: case DATA_CLEAR: break;
		case SIM_STUDY_SETUP: case SIM_STUDY_RESULT: emsg("Not here"); break;
		case COMPRESS: case DECOMPRESS: break;
		case MODE_UNSET: break;
		}
		
		lines_raw.push_back(new_lr(""));	
	}
	      
	input.set_all_files(all_files);
	
	if(model.trans_tree || model.trans_tree_output){
		stat_out.push_back(TT_N_ORIGIN);
		stat_out.push_back(TT_N_INF);
		stat_out.push_back(TT_UNOBS);
		stat_out.push_back(TT_TROOT);
		if(model.genetic_data.waifw_on) stat_out.push_back(TT_IPA);
		if(model.genetic_data.on){
			stat_out.push_back(TT_N_MUT_TREE);
			stat_out.push_back(TT_N_MUT_ORIGIN);
		}
	}
}


/// Clears any existing samples
void Output::clear()
{
	param_store.clear();
	state_store.clear();
	diagnostic_store.clear();
}


/// Removes more than double space
void Output::remove_double_space()
{
	auto j = 0u;
	while(j+2 < lines_raw.size()){
		if(trim(lines_raw[j].st) == "" && trim(lines_raw[j+1].st) == "" && trim(lines_raw[j+2].st) == ""){
			lines_raw.erase(lines_raw.begin()+j);
		}
		else j++;
	}
}


/// Erases a command starting at a given line
void Output::erase_command(unsigned int i)
{
	auto pad_before = false;
	if(i > 0 && trim(lines_raw[i-1].st) == "") pad_before = true;
	
	auto i_end = i+1;
	
	auto st = trim(lines_raw[i].st);
	if(st.length() >= 3 && st.substr(st.length()-3,3) == "\"[["){
		while(i_end < lines_raw.size() && !(lines_raw[i_end].st.length() >= 3 && lines_raw[i_end].st.substr(0,3) == "]]\"")) i_end++;
		if(i_end == lines_raw.size()) emsg("Problem removing output");
		i_end++;
	}

	auto pad_after = false;
	if(i_end < lines_raw.size() && trim(lines_raw[i_end].st) == "") pad_after = true;
	
	if(pad_before && pad_after) i_end++;
	
	lines_raw.erase(lines_raw.begin()+i,lines_raw.begin()+i_end); 
}


/// Creates a new lines_raw
LinesRaw Output::new_lr(string st) const
{
	LinesRaw lr; lr.st = st; lr.li = UNSET;
	return lr;
}


/// Finds a lines_raw line number
unsigned int Output::lr_find(unsigned int line_num) const
{
	for(auto i = 0u; i < lines_raw.size(); i++){
		if(lines_raw[i].li == line_num) return i;
	}
	return UNSET;
}


/// Determines if a directory exists
bool Output::directory_exist(const string &path) const
{
	struct stat st;
	if(stat(path.c_str(), &st) == -1) return false;
	return true;
}


/// Create a directory if it doesn't already exist
void Output::ensure_directory(const string &path) const 
{
	if(!op()) return;
	
	struct stat st;
	
	if(stat(path.c_str(), &st) == -1){  	            // Directory not found
#ifdef WINDOWS
		int ret = mkdir(path.c_str());
#else	
		int ret = mkdir(path.c_str(), S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH);
#endif
	
		if(ret == -1){
			run_error("Error creating the directory '"+path+"'");
		}
	}
}


/// Outputs a summary of the model and data to a file
void Output::summary(const Model &model) const
{
	if(diagdir == "") return; 
	
	auto file = diagdir+"/model.txt";

	ofstream fout(file);
	check_open(fout,file);

	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		
		fout << "SPECIES: " << sp.name << "   type: ";
		switch(sp.type){
		case POPULATION: fout << "population-based"; break;
		case INDIVIDUAL: fout << "individual-based"; break;
		case DETERMINISTIC: fout << "deterministic"; break;
		}

		fout << endl << endl;
		
		fout << "N: " << sp.N << endl;

		for(auto ci = 0u; ci < sp.ncla; ci++){
			const auto &cl = sp.cla[ci];
	
			fout << "Classification: " << cl.name << "  index: " << cl.index << "  coord: ";
			switch(cl.coord){
			case CARTESIAN: fout << "cartesian"; break;
			case LATLNG: fout << "latlng"; break;
			}
			fout << endl << endl;
			
			fout << "Compartments:" << endl;
			for(const auto &co : cl.comp){
				fout << co.name << "  branch: ";
				if(co.branch == true) fout << "true"; else fout << "false";
				
				if(sp.trans_tree == true && sp.infection_cl == ci){
					fout <<   "  infected: ";
					if(co.infected == COMP_INFECTED) fout << "true"; else fout << "false";
				}
				
				switch(cl.coord){
				case CARTESIAN: fout << "  x: " << co.x << "  y: " << co.y; break;
				case LATLNG: fout << "  lat: " << co.lat << "  lng: " << co.lng; break;
				}
				fout << endl;
			}		

			fout << endl;
	
			fout << "Transitions:" << endl;
			for(const auto &tr : cl.tra){
				fout << tr.name << "   ";
				if(tr.i == UNSET) fout << "+"; else fout << cl.comp[tr.i].name;

				fout << " -> ";
				if(tr.f == UNSET) fout << "-"; else fout << cl.comp[tr.f].name;

				fout << "    " << transtype_text(tr.type);
				
				fout << "    ";
				switch(tr.variety){
				case NORMAL: fout << "normal"; break;
				case SOURCE_TRANS: fout << "source"; break;
				case SINK_TRANS: fout << "sink"; break; 
				}
				
				fout << "   bp_set: "; if(tr.bp_set == true) fout << "true"; else fout << "false";
				fout << "   branch: "; if(tr.branch == true) fout << "true"; else fout << "false";
			
				fout << endl;
			}
			fout << endl;
		}
	
		if(false){
			fout << "Global Compartments:" << endl;
			for(const auto &co_gl : sp.comp_gl){
				fout << co_gl.name;
				if(sp.trans_tree == true){
					fout << "  infected: ";
					if(co_gl.infected == true) fout << "true"; else fout << "false";
				}
				fout << endl;
				for(auto cl = 0u; cl < sp.ncla; cl++){
					const auto &cla = sp.cla[cl];
					
					const auto &tlg = co_gl.tra_leave_group[cl];
					
					fout << cla.name << " ";
					if(tlg.branch == true) fout << "branch"; else fout << "no branch";
					fout << ": ";
					for(auto tgl : tlg.tr_list){
						const auto &tra = sp.tra_gl[tgl];
						fout << tra.name;
						
						if(tlg.branch == true){
							fout << " BP=";
							if(tra.bp_set == BP_DERIVED) fout << "* ";
							else fout << model.eqn[tra.bp.eq_ref].te_raw << " ";
						}
						fout << ", ";
					}	
					fout << endl;
				}
				
				fout << "pop affect: ";
				for(auto po : co_gl.pop_ref_simp) fout << model.pop[po].name << ", ";
				fout << endl;
			}

			fout << "Global Transitions:" << endl;
			for(const auto &tr_gl : sp.tra_gl){
				fout << tr_gl.name << "     ";
				if(tr_gl.i == UNSET) fout << "+";
				else fout << sp.comp_gl[tr_gl.i].name;
				fout << " -> ";
				if(tr_gl.f == UNSET) fout << "-";
				else fout << sp.comp_gl[tr_gl.f].name;
		
				fout << "  " << transtype_text(tr_gl.type) << "("; 
				for(auto j = 0u; j <  tr_gl.dist_param.size(); j++){
					if(j != 0) fout << ",";
					fout << model.eqn[tr_gl.dist_param[j].eq_ref].te_raw;
				}
				fout << ")";
		
				if(sp.trans_tree == true){
					switch(tr_gl.infection.type){
					case TRANS_INFECTION: fout << "  infection"; break;
					case TRANS_RECOVERY: fout << "  recovery"; break;
					case TRANS_INF_UNCHANGE: break;
					}
				}
		
				if(tr_gl.branch == true){
					if(tr_gl.bp_set == BP_DERIVED) fout << "     BP = *";
					else fout << "    BP = " << model.eqn[tr_gl.bp.eq_ref].te_raw;
				}
			
				fout << "   time vari: "; if(tr_gl.time_vari == true) fout << "true"; else fout << "false";
			
				fout << endl;
			}
			
			fout << "NM trans:" << endl;
			for(const auto &nmt : sp.nm_trans){
				fout << transtype_text(nmt.type);
				fout << " all_branches:" << nmt.all_branches;
				fout << " precalc_nm_rate:" << nmt.precalc_nm_rate;
				if(nmt.bp_eq != UNSET){
					fout << " bp=";
					if(nmt.bp_eq == BP_FROM_OTHERS) fout << "*"; else fout << model.eqn[nmt.bp_eq].te;
					fout << " bp_other=";
					for(auto e : nmt.bp_other_eq) fout << model.eqn[e].te << ",";
					fout << " bp_all=";
					for(auto e : nmt.bp_all_eq) fout << model.eqn[e].te << ",";
				}
				fout << " dist=";
				for(auto e : nmt.dist_param_eq_ref) fout << model.eqn[e].te << ",";
				fout << endl;
			}
			
			fout << "NM trans incomp:" << endl;
			for(const auto &nmti : sp.nm_trans_incomp){
				for(auto m : nmti.nmtrans_ref) fout << m << ",";
				fout << endl;
			}
		}
		
		fout << endl;

		for(auto ci = 0u; ci < sp.ncla; ci++){
			const auto &cl = sp.cla[ci];
			
			fout << "Local Swap for " << cl.name << ":" << endl; 
			for(const auto &sr : cl.swap_rep){
				fout << sr.name << endl;
			}
			fout << endl;
		}
	
		fout << "DATA:" << endl;
		
		for(const auto &ds : sp.source){
			switch(ds.cname){
			case INIT_POP_SIM: fout << "Init. pop sim"; break;
			case ADD_POP_SIM: fout << "Add pop sim"; break;
			case REMOVE_POP_SIM: fout << "Remove pop sim"; break;
			case ADD_IND_SIM: fout << "Add ind sim"; break;
			case REMOVE_IND_SIM: fout << "Remove ind sim"; break;
			case MOVE_IND_SIM: fout << "Move ind sim"; break; 
			case FORCED_TRANS_IND_SIM: fout << "Forced trans ind sim"; break; 
			case ADD_POP_POST_SIM: fout << "Add pop post-sim"; break;
			case REMOVE_POP_POST_SIM: fout << "Remove pop post-sim"; break;
			case ADD_IND_POST_SIM: fout << "Add ind post-sim"; break;
			case REMOVE_IND_POST_SIM: fout << "Remove ind post-sim"; break;
			case MOVE_IND_POST_SIM: fout << "Move ind post-sim"; break; 
			case FORCED_TRANS_IND_POST_SIM: fout << "Forced trans ind post-sim"; break; 
			case INIT_POP: fout << "Init pop"; break; 
			case ADD_POP: fout << "Add pop"; break; 
			case REMOVE_POP: fout << "Remove pop"; break;
			case ADD_IND: fout << "Add ind"; break; 
			case REMOVE_IND: fout << "Remove ind"; break;
			case MOVE_IND: fout << "Move ind"; break; 
			case FORCED_TRANS_IND_INF: fout << "Forced trans ind inf"; break; 
			case COMP_DATA: fout << "Comp data"; break; 
			case TRANS_DATA: fout << "Trans data"; break;
			case TEST_DATA: fout << "Test data"; break; 
			case POP_DATA: fout << "Pop data"; break; 
			case POP_TRANS_DATA: fout << "Pop trans data"; break; 
			case GENETIC_DATA: fout << "Genetic data"; break;
			case WAIFW_DATA: fout << "WAIFW data"; break;
			case PARAM_MULT: fout << "Parameter multiply"; break;
			default: fout << "Unknown data type"; break;
			}
	
			fout << "  "; 
			const auto &tab = ds.table;
			fout << tab.file << "  ncol: " << tab.ncol << "  nrow: " << tab.nrow;
			fout << endl;
		}
		fout << endl;
		
		fout << "NM_TRANS" << endl;
		for(const auto &nmt : sp.nm_trans){
			fout << transtype_text(nmt.type) << "  ";
		
			if(nmt.bp_eq != UNSET){
				if(nmt.bp_eq == BP_FROM_OTHERS) fout << "BP=*  ";
				else fout << "BP=" << model.eqn[nmt.bp_eq].te_raw << "  ";
			}
			for(auto eq : nmt.dist_param_eq_ref) fout << model.eqn[eq].te_raw << "  ";
			fout << endl;
		}
		fout << endl;
	
		fout << "FIXED EFFECTS" << endl;
		for(const auto &fe : sp.fix_effect){
			fout << fe.name << "   param:" << fe.th << endl;
		}
		fout << endl;
		
		fout << "INDIVIDUAL EFFECT GROUPS" << endl;
		for(const auto &ieg : sp.ind_eff_group){
			for(const auto &li : ieg.list) fout << li.name;
			fout << endl;
			fout << "Omega:" << endl;
			auto N = ieg.list.size();
			const auto &par = model.param[ieg.th];
			for(auto j = 0u; j < N; j++){
				for(auto i = 0u; i < N; i++){
					fout << par.name << "_" << ieg.list[j].name << "," << ieg.list[i].name << "  ";
				}
				fout << endl;
			}
			fout << "Markov_eqn_ref:";
			for(auto e : ieg.markov_eqn_ref) fout << e << " ";
			fout << endl;
			fout << "nm_trans_ref:";
			for(auto e : ieg.nm_trans_ref) fout << e << " ";
			fout << endl;
		}
		fout << endl;
	}
	
	if(model.genetic_data.on){
		fout << "GENETIC DATA:" << endl;
		fout << "# SNP=" << model.genetic_data.nSNP << endl;
		fout << "# obs=" << model.genetic_data.obs.size() << endl;
		fout << endl;
	}
	
	fout << "POPULATIONS:" << endl;
	for(const auto &po : model.pop){
		const auto &sp = model.species[po.p];
		
		fout << po.name << " in " << sp.name << ": ";
		for(auto k = 0u; k < po.ind_eff_mult.size(); k++){
			fout << "IE " << sp.ind_effect[po.ind_eff_mult[k]].name << "  "; 
		}
		
		for(auto k = 0u; k < po.fix_eff_mult.size(); k++){
			fout << "FE " << sp.fix_effect[po.fix_eff_mult[k]].name << "  "; 
		}
		
		for(const auto &te : po.term){
			fout << sp.comp_gl[te.c].name << "," << te.w << "  ";
		}
		
		if(false){
			fout << " ME: ";
			for(const auto &mer : po.markov_eqn_ref){
				const auto &sp = model.species[mer.p];
				for(auto e : mer.list){
					auto eq = sp.markov_eqn[e].eqn_ref;
					fout << model.eqn[eq].te_raw << "  ";
				}
			}				
		}
		fout << endl;
	}
		
	fout << endl;
	
	fout << "INDIVIDUAL OBSERVATIONS" << endl;
	if(false){
		for(auto p = 0u; p < model.nspecies; p++){
			const auto &sp = model.species[p];
		
			fout << "SPECIES: " << sp.name << "   type: " << endl;
	
			for(const auto &ind : sp.individual){
				fout << ind.name << ":" << endl;
				for(const auto &ob : ind.obs){
					fout << "t=" << model.calc_t(ob.tdiv) << " ";
					switch(ob.type){
					case OBS_TRANS_EV: case OBS_SOURCE_EV: case OBS_SINK_EV:
						fout << "Transition: ";
						for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
							fout << sp.tra_gl[tr].name << "=";
							unsigned int oe;
							if(ob.time_vari) oe = ob.obs_eqn_ref[tr];
							else oe = sp.obs_trans[ob.ref].obs_eqn_ref[tr];
							fout << model.eqn[sp.obs_eqn[oe]].te_raw << ", ";
						}
						break;
						
					case OBS_COMP_EV:
						{
							fout << "Compartment: ";
							const auto &claa = sp.cla[ob.cl];
							for(auto c = 0u; c < claa.comp.size(); c++){
								fout << claa.comp[c].name << "=";
								fout << model.eqn[sp.obs_eqn[ob.obs_eqn_ref[c]]].te_raw << ", ";
							}
						}
						break;
					
					default: emsg("Model output error 4"); break;
					}
					fout << endl;
				}
				fout << endl;
			}
		}	
	}
	else{
		fout << "Not output" << endl;
	}

	fout << "PARAMETERS" << endl;

	for(const auto &par : model.param){
		fout << par.name << "   ";
	
		switch(par.variety){
		case PRIOR_PARAM: fout << "prior"; break;
		case REPARAM_PARAM: fout << "reparam"; break;
		case DIST_PARAM: fout << "dist"; break;
		case CONST_PARAM: fout << "const"; break;
		case DYNAMIC_PARAM: fout << "dynamic"; break;
		case UNSET_PARAM: emsg("Error"); break;
		}
		
		fout << "  ";
		fout << "time_dep: "; if(par.time_dep == true) fout << "true"; else fout << "false";
		fout << endl;

		for(const auto &dep : par.dep){
			fout << "  index: " << dep.index << "  mult: " << dep.mult << " ";
			for(const auto &val : dep.list) fout << val << ",";	
			fout << endl;
		} 

		if(par.spline_info.on == true){
			fout << "  Spline: ";
			fout << "  ";
			fout << "smooth: "; if(par.spline_info.smooth == true) fout << "true"; else fout << "false";
			if(par.spline_info.smooth == true){
				switch(par.spline_info.smooth_type){
				case NORMAL_SMOOTH: fout << "Normal(" << par.spline_info.smooth_value << ")"; break;
				case LOG_NORMAL_SMOOTH: fout << "Log-Normal(" << par.spline_info.smooth_value << ")"; break;
				}
			}
			fout << "  times: ";
			for(auto tdiv : par.spline_info.knot_tdiv) fout << model.calc_t(tdiv) << ",";
			fout << endl;
		}

		switch(model.mode){
		case SIM:
			/*
			if(par.value.size() > 0){
				auto st = stringify(par.value,par.dep);
				fout << "  value: " << st;
			}
			
			
			fout << " parent: [";
			for(auto i = 0u; i < par.parent.size(); i++){
				if(i != 0) fout << ",";
				const auto &pp = par.parent[i];
				for(auto j = 0u; j < pp.size(); j++){
					if(j != 0) fout << "|";
					fout << model.param[pp[j].th].name << pp[j].index;
				}
			}			
			fout << "]  ";
			
			fout << " child: [";
			for(auto i = 0u; i < par.child.size(); i++){
				if(i != 0) fout << ",";
				const auto &pp = par.child[i];
				for(auto j = 0u; j < pp.size(); j++){
					if(j != 0) fout << "|";
					fout << model.param[pp[j].th].name << pp[j].index;
				}
			}			
			fout << "]  ";
			*/
			break;

		case INF: case EXT: case PPC:
			break;
			
		case DATA_SIM: case DATA_SHOW: case DATA_DEL: case DATA_CLEAR:
			break;
		
		case COMPRESS: case DECOMPRESS:
			break;
			
		default:  emsg("Model output error10"); break;
		}
		
		fout << endl;
		fout << endl;
	}
	
	if(false){
		fout << "PARAMETER VECTOR:" << endl;
		for(auto th = 0u; th < model.param_vec.size(); th++){
			const auto &pv = model.param_vec[th];
			fout << model.param_vec_name(th);
		
			if(false){
			//if(true){
				fout << "   affect: " << endl;
				for(auto &al : pv.affect_like){
					fout << print_affect_like(al);
				}
			}
			fout << endl;
		}
		fout << endl;
	}
		
	if(true){
		fout << "SPLINES:" << endl;
		for(auto i = 0u; i < model.spline.size(); i++){
			fout << model.spline_name(i) << endl;
		}
		fout << endl;
	}
	
	if(false){
		fout << "EQUATIONS:" << endl;
		for(const auto &eq : model.eqn){
			fout << eq.te_raw << "  ";
			if(eq.source_tr_gl.size() > 0){
				fout << "SOURCE TRANS: ";
				for(auto tr : eq.source_tr_gl) fout << model.species[eq.sp_p].tra_gl[tr].name <<", ";
			}
			fout << endl;
		}
		fout << endl;
	}
	
	if(false){
		fout << "DERIVED:" << endl;
		for(const auto &der : model.derive){
			fout << der.name << endl;
			for(const auto &eq : der.eq){
				fout << eq.te_raw << "   ref: " << eq.eq_ref << endl; 
			}
		}
		fout << endl;
	}
}


/// Outputs a summary of proprosals
void Output::prop_summary(string te) const
{
	if(!op()) return;
		
	if(debugging || false){ 
		cout << "proposal.txt output" << endl;
		auto file = "proposal.txt";
		ofstream fout(file);
		check_open(fout,file);
		fout << te;
		return;
	}

	if(diagdir == "") return;
	auto file = diagdir+"/proposal.txt";
	ofstream fout(file);
	check_open(fout,file);
	fout << te;
}


// Prints how the state properties are altered
string Output::print_affect_like(const AffectLike &al) const
{
	stringstream ss;
	
	switch(al.type){
	case OBS_EQN_AFFECT:
		{
			const auto &sp = model.species[al.num];
			ss << "AFFECT obs eqn for species " << sp.name;
		}
		break;
		
	case LIKE_UNOBS_TRANS_AFFECT:
		{
			const auto &sp = model.species[al.num];
			ss << "AFFECT like unobs trans for species " << sp.name << " equation " << model.eqn[sp.obs_trans_eqn[al.num2]].te;
		}
		break;
		
	case POP_DATA_CGL_TGL_AFFECT:
		{
			const auto &sp = model.species[al.num];
			ss << "AFFECT pop data cgl tgl for species " << sp.name;
		}
		break;
		
	case LIKE_OBS_IND_AFFECT:
		{
			ss << "AFFECT like obs ind for species " << model.species[al.num].name;
		}
		break;
		
	case LIKE_OBS_POP_AFFECT:
		{
			ss << "AFFECT like obs pop for species " << model.species[al.num].name;
		}
		break;
		
	case LIKE_OBS_POP_TRANS_AFFECT:
		{
			ss << "AFFECT like obs pop_trans for species " << model.species[al.num].name;
		}
		break;
		
	case MARKOV_POP_AFFECT:
		{
			ss << "AFFECT markov pop" << model.species[al.num].tra_gl[al.num2].name;
		}
		break;
		
	case LIKE_IE_AFFECT:
		{
			const auto &ieg = model.species[al.num].ind_eff_group[al.num2];
			ss << "AFFECT IE likelihood: ";
			for(auto li : ieg.list) ss << li.name << ", ";
		}
		break;
	
	case LIKE_INIT_COND_AFFECT:
		{
			ss << "AFFECT likelihood init cond: " <<  model.species[al.num].name;
		}
		break;
		
	case PRIOR_INIT_COND_AFFECT:
		{
			ss << "AFFECT prior init cond ";
		}
		break;
		
	case EXP_IE_AFFECT:
		{
			const auto &ind_eff = model.species[al.num].ind_effect[al.num2];
			ss << "AFFECT  exp ie: " <<  ind_eff.name;
		}
		break;
	
	case OMEGA_AFFECT:
		{
			const auto &ieg = model.species[al.num].ind_eff_group[al.num2];
			ss << "AFFECT omega: ";
			for(auto li : ieg.list) ss << li.name << ", ";
		}
		break;
				
	case NM_TRANS_AFFECT:
		{
			const auto &sp = model.species[al.num];
			const auto &nm = sp.nm_trans[al.num2];
			ss << "AFFECT Nonmarkovian trans affect: " << nm.name << " ";
			ss << model.eqn[nm.dist_param_eq_ref[0]].te_raw << endl;	
		}
		break;
		
	case NM_TRANS_BP_AFFECT:
		{
			const auto &nm = model.species[al.num].nm_trans[al.num2];
			ss << "AFFECT Nonmarkovian BP affect: ";
			if(nm.bp_eq == BP_FROM_OTHERS) ss << "*" << endl;
			else ss << model.eqn[nm.bp_eq].te_raw << endl;	
		}
		break;
		
	case NM_TRANS_INCOMP_AFFECT:
		{
			const auto &nm = model.species[al.num].nm_trans_incomp[al.num2];
			ss << "AFFECT Incomplete Nonmarkovian trans affect: " << nm.name << endl;	
		}
		break;
	
	/*
	case POP_AFFECT:
		{
			ss << "AFFECT Population affect" << endl;	
		}
		break;
	*/
	
	case SPLINE_PRIOR_AFFECT:
		{
			ss << "AFFECT Spline Prior affect " << model.spline_name(al.num) << endl;	
		}
		break;
		
	case IEG_PRIOR_AFFECT:
		{
			const auto &iegr = model.ieg_ref[al.num];
			ss << "AFFECT IEG Prior affect " << model.species[iegr.p].ind_eff_group[iegr.i].name << endl;	
		}
		break;
		
	case PRIOR_AFFECT:
		{
			ss << "AFFECT Prior affect " << model.param_vec_name(al.num) << endl;	
		}
		break;
	
	case DIST_AFFECT:
		{
			ss << "AFFECT Distribution affect " << model.param_vec_name(al.num) << endl;	
		}
		break;
		
	case MARKOV_VALUE_AFFECT:
		{
			auto eq = model.species[al.num].markov_eqn[al.num2].eqn_ref;
			ss << "AFFECT Markov Value " << model.eqn[eq].te_raw << " " << al.num2 << endl;
		}
		break;
		
	case INDFAC_INT_AFFECT:
		{
			auto &sp = model.species[al.num];
			ss << "AFFECT Indfac Ind  species" << sp.name << endl;
			
		}
		break;
		
	case EXP_FE_AFFECT:
		{
			const auto &fe = model.species[al.num].fix_effect[al.num2];
			ss << "AFFECT Set exp_fe for " << fe.name << endl;
		}
		break;
	
	case MARKOV_LIKE_AFFECT: 
		{
			auto eq = model.species[al.num].markov_eqn[al.num2].eqn_ref;
			ss << "AFFECT Markov Like " << model.eqn[eq].te_raw << endl; 
		}
		break;
		
	case LIKE_GENETIC_PROCESS_AFFECT:
		ss << "AFFECT Genetic Process Like " << endl;
		break;
		
		
	case GENETIC_VALUE_AFFECT:
		ss << "AFFECT Genetic Value " << endl;
		break;
		
	case LIKE_GENETIC_OBS_AFFECT:
		ss << "AFFECT Genetic Obs Like " << endl;
		break;
		
	case IIF_W_AFFECT:
		ss << "AFFECT IIF W" << endl;
		break;
		
	case POPNUM_IND_W_AFFECT:
		{
			const auto &pop = model.pop[al.num];
			ss << "AFFECT popnum ind w " << pop.name << endl;
		}
		break;
		
	case AFFECT_MAX: break;
	}
	
	if(al.list.size() != 0){
		switch(al.type){
		/*
		case POP_AFFECT:
			ss << "   Populations affected: ";	
			for(auto k : al.list) ss << model.pop[k].name << ","; 
			break;
		*/
		
		case OBS_EQN_AFFECT:
			ss << "   Obs Eqn affected: ";	
			for(auto i : al.list){
				const auto &eqn = model.eqn[model.species[al.num].obs_eqn[i]];
				ss << eqn.te_raw << ", ";
			}
			break;
			
		case LIKE_OBS_IND_AFFECT:
			ss << "   Ind affected: ";	
			if(al.list.size() ==  model.species[al.num].individual.size()) ss << "All";
			else{
				for(auto i : al.list) ss << model.species[al.num].individual[i].name << ",";
			}
			break;
				
		case LIKE_OBS_POP_AFFECT:
			ss << "   Pop data affected: ";	
			for(auto i : al.list) ss << i << ",";
			break;
							
		case LIKE_OBS_POP_TRANS_AFFECT:
			ss << "   Pop trans data affected: ";	
			for(auto i : al.list) ss << i << ",";
			break;
			
		default:	
			ss << "   Times affected: ";	
			
			if(al.list.size() == al.map.size()) ss << " All";
			else ss << model.str_time_range(al.list);	
			break;
		}
		ss << endl;	
	}

	return ss.str();	
}


/// Converts a type into text;
string Output::transtype_text(TransType type) const 
{
	switch(type){
	case EXP_RATE: return "Exp(rate)"; 
	case EXP_MEAN: return "Exp(mean)"; 
	case EXP_RATE_NM: return "Exp(rate) NM"; 
	case EXP_MEAN_NM: return "Exp(mean) NM"; 
	case GAMMA: return "Gamma";
	case ERLANG: return "Erlang"; 
	case LOG_NORMAL: return "Log-normal"; 
	case WEIBULL: return "Weibull";
	case PERIOD: return "Period";
	}
	return "Error";
}


/// Outputs a summary of the data to a file
void Output::data_summary(const Model &model) const
{
	if(!op() || diagdir == "") return;

	auto file = diagdir+"/data.txt";
	ofstream fout(file);
	check_open(fout,file);
	
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		
		fout << "SPECIES: " << sp.name << endl;
		
		fout << "ENTER:" << endl;
		for(const auto &en : sp.enter){
			fout << en.name << " "<< model.calc_t(en.tdiv);
			if(en.c_set != UNSET){
				fout << "  " << sp.comp_gl[en.c_set].name << endl;
			}
			else{
				fout << endl;
				for(auto cl = 0u; cl < sp.ncla; cl++){
					const auto &claa = sp.cla[cl];
					const auto &en_cl = en.cla[cl];
					if(en_cl.c_set != UNSET){
						fout << " " << claa.comp[en_cl.c_set].name << endl;
					}
					else{
						fout << " ";
						auto flag = false;
						for(auto c = 0u; c < claa.ncomp; c++){
							auto te = en_cl.eqn[c].te;
							if(te != "0"){
								if(flag == true) fout << ","; 
								flag = true;
								fout << claa.comp[c].name << ":" << te;
							}
						}
					}
				}
			}
		}
	
		for(const auto &ind : sp.individual){
			fout << ind.name << ": ";
			for(const auto &ev : ind.ev){
				switch(ev.type){
				case ENTER_EV: fout << "enter [" << ind.enter_ref <<"]"; break;
				case LEAVE_EV: fout << "leave"; break;
				case MOVE_EV: fout << "move to " << sp.cla[ev.cl].comp[ev.move_c].name; break;
				case M_TRANS_EV: fout << "markov trans " << sp.cla[ev.cl].tra[ev.tr].name; break;	
				case NM_TRANS_EV: fout << "non-markov trans " << sp.cla[ev.cl].tra[ev.tr].name; 
				break;
				}
				fout << "," << model.calc_t(ev.tdiv) << "  ";
			}
			fout << endl;
			
			fout << print_obs_data(p,ind.obs);
		}
		fout << endl;
		
		fout << "Population filter:" << endl;
		for(const auto &pf : sp.pop_filter){
			fout << pf.name << endl;
			if(pf.time_vari == false){
				for(auto c : pf.c_nonzero){ 
					auto om = pf.comp_obs_mod_ref[c];
					const auto &eq = model.eqn[sp.obs_eqn[om]];
					fout << "  " << sp.comp_gl[c].name << " eq=" << eq.te_raw;
					fout << " obsmodref=" << om << endl;
				}
			}
		}
		
		fout << "Population data:" << endl;
		for(const auto &pd : sp.pop_data){
			fout << "t=" << model.calc_t(pd.tdiv) << "  value=" << pd.value;
			switch(pd.type){
			case NORMAL_OBS: fout << "  normal(sd=" << pd.obs_mod_val << ")"; break;
			case POISSON_OBS: fout << "  poisson()"; break;
			case NEGBIN_OBS: fout << "  neg-binomial(p=" << pd.obs_mod_val << ")"; break;
			}
		
			const auto &pf = sp.pop_filter[pd.ref];
			if(pf.time_vari == true){
				for(auto c : pf.c_nonzero){ 
					auto om = pd.comp_obs_mod_ref[c];
					const auto &eq = model.eqn[sp.obs_eqn[om]];
					fout << "  " << sp.comp_gl[c].name << " eq=" << eq.te_raw;
					fout << " obsmodref=" << om << endl;
				}
			}
		}
		fout << endl;
		
		fout << "Pop Trans filter:" << endl;
		for(const auto &ptf : sp.pop_trans_filter){
			fout << ptf.name << endl;
			if(ptf.time_vari == false){
				for(auto tr : ptf.tr_nonzero){ 
					auto om = ptf.trans_obs_mod_ref[tr];
					const auto &eq = model.eqn[sp.obs_eqn[om]];
					fout << "  " << sp.tra_gl[tr].name << " eq=" << eq.te_raw;
					fout << " obsmodref=" << om << endl;
				}
			}
		}
		
		fout << "Pop Trans data:" << endl;
		for(const auto &ptd : sp.pop_trans_data){
			fout << "start=" << model.calc_t(ptd.tdivmin);
			fout << "  end=" << model.calc_t(ptd.tdivmax);
			fout << "  value=" << ptd.value;
			
			switch(ptd.type){
			case NORMAL_OBS: fout << "  normal(sd=" << ptd.obs_mod_val << ")"; break;
			case POISSON_OBS: fout << "  poisson()"; break;
			case NEGBIN_OBS: fout << "  neg-binomial(p=" << ptd.obs_mod_val << ")"; break;
			}
			fout << endl;
			
			const auto &ptf = sp.pop_trans_filter[ptd.ref];
			if(ptf.time_vari == true){
				for(auto tr : ptf.tr_nonzero){ 
					auto om = ptd.trans_obs_mod_ref[tr];
					const auto &eq = model.eqn[sp.obs_eqn[om]];
					fout << "  " << sp.tra_gl[tr].name << " eq=" << eq.te_raw;
					fout << " obsmodref=" << om << endl;
				}
			}
		}
		fout << endl;
		
		fout << "Observation equation:" << endl;
		for(auto eq : sp.obs_eqn){
			fout << model.eqn[eq].te_raw << endl;
		}
	}
}


/// Prints a set of initial conditions
void Output::print_initc(const vector <InitCondValue> &initc) const
{
	if(com_op == true) return;
	
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		const auto &ic = sp.init_cond;
	
		cout << "Initial conditions for '"+sp.name+"':" << endl;
		
		switch(ic.type){
		case INIT_POP_FIXED:
			cout << "Fixed:" << endl;
			for(auto c = 0u; c < sp.comp_gl.size(); c++){
				cout << sp.comp_gl[c].name << " " << ic.cnum[c] << endl;
			}
			break;
	
		case INIT_POP_DIST:
			if(ic.focal_cl != UNSET){
				auto fc = ic.focal_cl;
				cout << "Focal: " << sp.cla[fc].name << endl;
				for(auto c = 0u; c < sp.cla[fc].ncomp; c++){
					cout << "Prior for " << sp.cla[fc].comp[c].name << ": ";
					cout << get_prior_string(ic.comp_prior[c]) << endl;
				}
				for(auto cl = 0u; cl < sp.ncla; cl++){
					if(cl != fc){
						cout << "Alpha for population in " << sp.cla[cl].name << ": ";
						for(auto c = 0u; c < sp.cla[cl].ncomp; c++){
							const auto &co = sp.cla[cl].comp[c];
							if(!co.erlang_hidden) cout << ic.alpha_focal[cl][c] << ", "; 
						}
						cout << endl;
					}
				}
			}
			else{
				cout << "Total population prior: ";
				cout << get_prior_string(ic.pop_prior) << endl;
				cout << "Alpha values:" << endl;
				for(auto c = 0u; c < sp.comp_gl.size(); c++){
					const auto &co = sp.comp_gl[c];
					if(!co.erlang_hidden) cout << sp.comp_gl[c].name << " "<< ic.alpha[c] << endl; 
				}			
			}
			break;
			
		case INIT_POP_NONE:
			cout << "No initial population set" << endl;
			return;
		}
	
		cout << "Value:" << endl;
		for(auto c = 0u; c < sp.comp_gl.size(); c++){
			cout << initc[p].cnum.size() << " " << c << " hhh" << endl;
			cout << sp.comp_gl[c].name << " " << initc[p].cnum[c] << endl;
		}
	}
	cout << endl;
}


/// Outputs a parameter sample 
string Output::trace_init() const 
{
	stringstream ss;
	
	ss << "State";
	for(auto th = 0u; th < model.param.size(); th++){
		const auto &par = model.param[th];
		
		if(par.trace_output){
			auto pn = replace_arrow(par.name);
			pn = add_escape_char(pn);
			
			if(par.dep.size() == 0){		
				ss << ",\"" << pn << "\"";
			}
			else{
				if(model.is_symmetric(par)){  // Outputs covariance matrix
					auto L = par.dep[0].list.size();
					for(auto j = 0u; j < L; j++){  // Diagonal elements
						ss << ",\"" << pn << "_";
						ss << par.dep[0].list[j] << "," << par.dep[0].list[j];
						ss << "\"";
					}
					
					for(auto j = 0u; j < L; j++){  // Off-diagonal elements
						for(auto i = j+1; i < L; i++){	
							ss << ",\"" << model.exchange_omega(pn) << "_";
							ss << par.dep[0].list[j] << "," << par.dep[0].list[i];
							ss << "\"";
						}
					}
				}
				else{
					for(auto j = 0u; j < par.N; j++){
						if(model.par_ele_set(th,j)){
							ss << ",\"" << pn << "_";
							for(auto k = 0u; k < par.dep.size(); k++){
								const auto &dp = par.dep[k];
								auto m = (unsigned int)(j/dp.mult)%dp.list.size();
								if(k != 0) ss << ",";
								ss << dp.list[m];
							}
							ss << "\"";
						}
					}
				}
			}
		}
	}
	
	for(auto i = 0u; i < model.derive.size(); i++){
		const auto &der = model.derive[i];
		if(der.time_dep == false){
			if(der.dep.size() == 0){
				ss << ",\"" << der.name << "\"";
			}
			else{
				for(auto j = 0u; j < der.eq.size(); j++){
					ss << ",\"" << der.name << "_";
					for(auto k = 0u; k < der.dep.size(); k++){
						const auto &dp = der.dep[k];
						auto m = (unsigned int)(j/dp.mult)%dp.list.size();
						if(k != 0) ss << ",";
						ss << dp.list[m];
					}
					ss << "\"";
				}
			}
		}
	}
	
	if(model.trans_tree || model.trans_tree_output){
		ss << ",N^origin,N^infected,N^unobs,t^root";
		
		if(model.genetic_data.waifw_on){
			ss << ",α^IPA";
		}
				
		if(model.genetic_data.on){
			ss << ",N^mut-tree,N^mut-origin,L^gen-obs-exp";	
		}		
	}
	
	for(const auto &sp : model.species){
		if(sp.type == INDIVIDUAL) ss << ",N^" << sp.name << "-total";;
	}
	
	ss << ic_output_head();
	
	ss << ",L^markov,L^non-markov,L^ie,L^dist,L^obs,L^genetic-proc,L^genetic-obs,L^init";

	if(model.mode == INF || model.mode == EXT) ss << ",Prior";
		
	ss << endl;
	
	return ss.str();
}


/// Outputs the parameter file columns for initial conditions
string Output::ic_output_head() const 
{
	stringstream ss;
	
	for(const auto &sp : model.species){
		const auto &ic = sp.init_cond;
		if(ic.type == INIT_POP_DIST){
			if(ic.focal_cl == UNSET){
				ss << ",N^" << sp.name;
				for(auto c = 0u; c < sp.comp_gl.size(); c++){
					const auto &co = sp.comp_gl[c];
					if(co.erlang_hidden == false) ss << ",f^init_(" << co.name << ")";
				}
			}
			else{
				const auto &claa = sp.cla[ic.focal_cl];
				for(auto c = 0u; c < claa.comp.size(); c++){
					const auto &co = claa.comp[c];
					if(!co.erlang_hidden) ss << ",N^init_(" << co.name << ")";
				}
				for(auto cl = 0u; cl < sp.ncla; cl++){
					if(cl != ic.focal_cl){
						const auto &claa = sp.cla[cl];
						for(auto c = 0u; c < claa.comp.size(); c++){
							const auto &co = claa.comp[c];
							if(!co.erlang_hidden) ss << ",f^init_(" << co.name << ")";
						}
					}
				}
			}
		}
	}
	
	return ss.str();
}
	
	
/// Outputs the initial conditions
string Output::ic_output(const Particle &part) const
{
	stringstream ss;
	for(auto p = 0u; p < model.species.size(); p++){
		const auto &sp = model.species[p];
		const auto &ic = sp.init_cond;
		const auto &icv = part.species[p].init_cond_val;
		
		if(ic.type == INIT_POP_DIST){
			if(ic.focal_cl == UNSET){
				ss << "," << icv.N_total;
				for(auto c = 0u; c < sp.comp_gl.size(); c++){
					const auto &co = sp.comp_gl[c];
					if(!co.erlang_hidden) ss << "," << icv.frac[c];
				}
			}
			else{
				const auto &claa = sp.cla[ic.focal_cl];
				for(auto c = 0u; c < claa.comp.size(); c++){
					const auto &co = claa.comp[c];
					if(!co.erlang_hidden) ss << "," << icv.N_focal[c];
				}
				for(auto cl = 0u; cl < sp.ncla; cl++){
					if(cl != ic.focal_cl){
						const auto &claa = sp.cla[cl];
						for(auto c = 0u; c < claa.comp.size(); c++){
							const auto &co = claa.comp[c];
							if(!co.erlang_hidden) ss << "," << icv.frac_focal[cl][c];
						}
					}
				}
			}
		}
	}

	return ss.str();
}


/// Sets inference property (needed for anneal scan)	
void Output::set_inference_prop(double value, string tag, double def)
{
	if(!op()) return;
	
	auto te = " "+tag;
	auto len = te.length();
	
	for(auto j = 0u; j < lines_raw.size(); j++){
		auto st = trim(lines_raw[j].st);
		
		auto spl = split(st,' ');

		if(spl[0] == "inference"){
			auto k = 0u; while(k < st.length()-len && st.substr(k,len) != te) k++;
			if(k < st.length()-len){ 
				auto kk = k+len;
				while(kk < st.length() && st.substr(kk,1) != "=") kk++;
				kk++;
				while(kk < st.length() && st.substr(kk,1) == " ") kk++;
				auto kstart = kk;
				while(kk < st.length() && st.substr(kk,1) != " ") kk++;
				auto kend = kk;
				
				st = st.substr(0,kstart)+to_str(value)+st.substr(kend);
			}
			else{ // Adds to end
				if(value != def){
					st += te+"=" + to_str(value);
				}
			}
			lines_raw[j].st = st;
			return;
		}
	}
	emsg("Could not find inference");
}


/// Convert number to string
string Output::to_str(double num) const
{
	stringstream ss; ss << num;
	return ss.str();
}


/// Outputs a parameter sample
void Output::param_sample(unsigned int s, unsigned int chain, State &state)
{
	timer[PARAM_OUTPUT] -= clock();
	auto part = state.generate_particle(s,chain,false);

	param_store.push_back(part);
	
	if(sampledir != "" && chain != GEN_PLOT){
		auto nchain = model.details.nchain;
		
		string na = sampledir+"/"+get_file_name("param",chain,nchain,".csv"); 
		
		if(s == 0){
			ofstream fout(na);
			check_open(fout,na);
			fout << trace_init();		
		}
		
		{
			ofstream fout(na,std::ios::app);
			auto value = param_value_from_vec(part);
			fout << param_output(part,value);
		}
	}
	
	timer[PARAM_OUTPUT] += clock();
}


/// Outputs a parameter sample 
void Output::param_sample(const Particle &part)
{
	timer[PARAM_OUTPUT] -= clock();
	param_store.push_back(part);
	timer[PARAM_OUTPUT] += clock();
}


/// Gets parameter vector from a row in the loaded table (used for EXT)
vector < vector <double> > Output::get_param_from_table_row(const vector <string> &row, const vector <unsigned int> &stat_out_col) const
{
	vector <double> vec;
	
	for(auto i = 1u; i < row.size(); i++){
		auto val = number(row[i]);
		if(val == UNSET) emsg("Loaded row not a number");
		vec.push_back(val);
	}
	
	auto k = 0u;
	
	vector < vector <double> > value;
	
	auto npar = model.param.size();
	
	value.resize(model.param.size());
	for(auto th = 0u; th < npar; th++){
		const auto &par = model.param[th];
		if(par.trace_output){
			if(model.is_symmetric(par)){  // Outputs covariance matrix
				auto L = par.dep[0].list.size();
				value[th].resize(L*L);
				for(auto j = 0u; j < L; j++){  // Diagonal elements
					value[th][j*L+j] = vec[k]; k++;
				}
	
				for(auto j = 0u; j < L; j++){  // Off-diagonal elements
					for(auto i = j+1; i < L; i++){	
						value[th][j*L+i] = vec[k]; 
						value[th][i*L+j] = vec[k]; 
						k++;
					}
				}
			}
			else{			
				value[th].resize(par.N);
				for(auto j = 0u; j < par.N; j++){
					value[th][j] = vec[k]; k++; 
				}
			}
		}
	}
	
	for(auto k = 0u; k < stat_out_col.size(); k++){
		vector <double> vec;
		vec.push_back(number(row[stat_out_col[k]]));
	
		value.push_back(vec);
	}
	
	return value;
}


/// Outputs a parameter sample 
string Output::param_output(const Particle &part, const vector < vector <double> > &value) const
{	
	stringstream ss;
	ss << part.s;

	for(auto th = 0u; th < model.param.size(); th++){
		const auto &par = model.param[th];
		if(par.trace_output){
			if(model.is_symmetric(par)){  // Outputs covariance matrix
				auto L = par.dep[0].list.size();
				for(auto j = 0u; j < L; j++){  // Diagonal elements
					ss << "," << value[th][j*L+j];
				}
	
				for(auto j = 0u; j < L; j++){  // Off-diagonal elements
					for(auto i = j+1; i < L; i++){	
						ss << "," << value[th][j*L+i]; 
					}
				}
			}
			else{			
				for(auto j = 0u; j < par.N; j++){
					if(model.par_ele_set(th,j)){
					if(th >= value.size()) emsg("r");
						if(j >= value[th].size()) emsg("r2");
						ss << "," << value[th][j];
					}
				}
			}
		}
	}
	
	auto dir_out = part.dir_out;
	for(auto i = 0u; i < model.derive.size(); i++){
		const auto &der = model.derive[i];
		if(der.time_dep == false){
			const auto &out = dir_out[i];
			
			if(der.dep.size() == 0){
				ss << "," << out.value_str[0];
			}
			else{
				for(auto j = 0u; j < der.eq.size(); j++){
					ss << "," << out.value_str[j];
				}
			}
		}
	}

	//if(model.trans_tree){ 
	if(model.trans_tree || model.trans_tree_output){ 
		const auto &tts = part.trans_tree_stats;
		ss << "," << tts.N_origin << "," << tts.N_inf <<"," << tts.N_unobs << "," << tts.t_root;
		
		if(model.genetic_data.waifw_on){
			ss << "," << tts.IPA;
		}
		
		if(model.genetic_data.on){
			ss << "," << tts.N_mut_tree << "," << tts.N_mut_origin << "," << tts.genetic_obs_expected;
		}		
	}
	
	for(auto p = 0u; p < model.species.size(); p++){
		if(model.species[p].type == INDIVIDUAL){
			ss << "," << part.species[p].nindividual;
		}
	}
	
	ss << ic_output(part);
	
	const auto &like = part.like;
	
	if(std::isnan(like.init_cond)) emsg("pp");
	ss << "," << like.markov << "," << like.nm_trans << "," << like.ie << "," << like.dist << "," << like.obs << "," << like.genetic_process << "," << like.genetic_obs << "," << like.init_cond;

	if(model.mode == INF || model.mode == EXT){
		ss << "," << like.prior+like.prior_bounded+like.spline_prior+like.init_cond_prior;
	}
	
	ss << endl;
	return ss.str();
}


/// Outputs a state sample
void Output::state_sample(unsigned int s, unsigned int chain, State &state)
{
	timer[STATE_OUTPUT] -= clock();

	state.check_final_li_wrong();

	auto store_state = true;
	
	if(model.deterministic){
		state.determinisitic_resimulate();
	}

	auto part = state.generate_particle(s,chain,store_state);
	state_store.push_back(part);

	timer[STATE_OUTPUT] += clock();
}

 
/// Outputs a state sample
void Output::state_sample(const Particle &part)
{
	timer[STATE_OUTPUT] -= clock();
	state_store.push_back(part);
	timer[STATE_OUTPUT] += clock();
}

	
/// Outputs a state sample
string Output::state_output(const Particle &part,	vector <string> &ind_key, Hash &hash_ind) const
{
	auto value = param_value_from_vec(part); 
	
	stringstream ss;
	ss << "<<STATE " << part.s << ">>" << endl << endl;
	
	ss << "<PARAMETERS>" << endl;
	
	ss << output_param(value);

	if(use_ind_key == false){
		ss << "<TIMEPOINT " << model.details.t_start << ":" <<  model.details.dt << ":" << model.details.t_end << ">" << endl;
	}
	
	ss << endl;
	
	// First extracts individual names and puts them in the key (otherwise reordering with trans-tree)
	vector < vector <string> > key_name;
	key_name.resize(model.nspecies);
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		const auto &ssp = part.species[p];
		if(sp.type == INDIVIDUAL){
			for(auto i = 0u; i < ssp.individual.size(); i++){
				const auto &ind = ssp.individual[i];
				key_name[p].push_back(get_ind_name(ind,ind_key,hash_ind));
			}
		}
	}
	
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		const auto &ssp = part.species[p];
	
		ss << "<SPECIES \"" << sp.name << "\">" << endl;
		ss << endl;
			
		switch(sp.type){
		case POPULATION: case DETERMINISTIC:
			{
				ss << "<INITIAL POPULATION>" << endl;
				ss << "compartment,population" << endl;
				for(auto c = 0u; c < sp.comp_gl.size(); c++){
					ss << sp.comp_gl[c].name << "," << ssp.init_cond_val.cnum[c] << endl;
				}
				ss << endl;
				
				const auto &tp = model.timepoint;
				auto T = tp.size()-1;
				
				if(sp.add_rem_pop_on){
					ss << "<POPULATION CHANGE>" << endl;
					ss << "tp,compartment,change" << endl;
					for(auto ti = 0u; ti < T; ti++){
						for(auto c : sp.add_rem_pop_change[ti]){
							ss << ti << "," << sp.comp_gl[c].name << "," 
									<< sp.add_rem_pop[ti][c] << endl;
						}
					}
					ss << endl;
				}					
				
				ss << "<TRANSITIONS>" << endl;
				// A compressed format
				for(auto i = 0u; i < sp.tra_gl.size(); i++){
					auto pn = replace_arrow(sp.tra_gl[i].name); 
					ss << pn << ":";
					
					auto flag = false;
					auto ti = 0u;
					while(ti < T){
						if(flag == true) ss << ","; 
						flag = true;
						
						if(ssp.trans_num[i][ti] == 0){
							auto num = 0u;
							while(ti < T && ssp.trans_num[i][ti] == 0){ ti++; num++;}
							
							if(num == 0) ss << "0"; 
							else ss << "Z" << num;
						}
						else{
							ss << ssp.trans_num[i][ti];
							ti++;
						}
					}
					ss << endl;
				}
				ss << endl;
			}
			break;
			
		case INDIVIDUAL:
			{
				ss << "<INDIVIDUALS>" << endl;
				ss << "index,source";
				for(auto i = 0u; i < sp.ind_effect.size(); i++) ss << "," << sp.ind_effect[i].name;
				ss << ",events" << endl;
				for(auto i = 0u; i < ssp.individual.size(); i++){
					const auto &ind = ssp.individual[i];
	
					ss << key_name[p][i] << ",";
					
					if(i >= sp.nindividual_in && i < sp.nindividual_obs){
						ss << "no";
						for(auto i = 0u; i < sp.ind_effect.size(); i++) ss << "," << ind.exp_ie[i]; 
						ss << ",unobserved";
						
						if(ind.ev.size() != 0) emsg("Should not have an event");
					}
					else{
						if(ind.ev.size() == 0) emsg("Should have an event");
						
						const auto &ev = ind.ev[0];
						switch(ev.type){
						case ENTER_EV: ss << "no"; break;
						case NM_TRANS_EV: case M_TRANS_EV:
							{
								const auto &tr = sp.tra_gl[ev.tr_gl];
								if(tr.variety != SOURCE_TRANS) emsg("Should be source");
								ss << "yes";
							}
							break;
							
						case LEAVE_EV: case MOVE_EV: 
							emsg("Should not start with this event");
							break;
						}
				
						for(auto i = 0u; i < sp.ind_effect.size(); i++) ss << "," << ind.exp_ie[i]; 
						ss << ",";
						auto c = UNSET;
						for(auto e = 0u; e < ind.ev.size(); e++){
							const auto &ev = ind.ev[e];
							auto cnew = c;
							
							if(e != 0) ss << " ";
							switch(ev.type){
							case ENTER_EV:
								{
									if(c != UNSET) emsg("Inconsistent");
									cnew = ev.c_after; 
									ss << sp.comp_gl[cnew].name;
									infection_info(ev.ind_inf_from,p,part,ss,ind_key,hash_ind);
								}
								break;

							case LEAVE_EV: 
								cnew = UNSET; 
								ss << "-"; 
								break;
								
							case MOVE_EV: 
								if(c != UNSET){
									auto cl = ev.cl;
									cnew = sp.update_c_comp(c,cl,ev.move_c);
									ss << "move->" << sp.cla[cl].comp[ev.move_c].name;
									infection_info(ev.ind_inf_from,p,part,ss,ind_key,hash_ind);
								}
								break;
								
							case M_TRANS_EV: case NM_TRANS_EV: 
								{
									const auto &trg = sp.tra_gl[ev.tr_gl];
									if(trg.i == UNSET) ss << replace_arrow(trg.name);
									else{
										const auto &tr = sp.cla[trg.cl].tra[trg.tr];
										ss << replace_arrow(tr.name);
									}
									
									infection_info(ev.ind_inf_from,p,part,ss,ind_key,hash_ind);
									
									if(c != trg.i) emsg("Inconsist");
									cnew = trg.f;
								}
								break;
							}
							ss << ":" << model.calc_t(ev.tdiv);
							c = cnew;
						}
					}
					ss << endl;
				}
				ss << endl;
			}
			break;
			
		default:
			emsg("op error");
			break;
		}
		
		for(auto i = 0u; i < sp.intervention.size(); i++){
			const auto &inter = sp.intervention[i];
			switch(inter.type){
			case TEST_AND_CULL_INT:
				{
					ss << "<TEST-AND-CULL \""+inter.name << "\">" << endl;
					ss << "ID,t,Result" << endl;
					const auto &data = ssp.inter_data[i].data;
					
					for(auto &row : data){
						if(row[2] != UNSET){
							auto &ind = ssp.individual[row[0]];
							auto name = get_ind_name(ind,ind_key,hash_ind);
							ss << name << "," << tstr(row[1]) << ",";
						
							if(row[2] == 1) ss << inter.diag_pos;
							else ss << inter.diag_neg;	
							ss << endl;
						}
					}
					ss << endl;
				}
				break;
				
			default:
				emsg("intervention not here");
				break;
			}
		}
		
		if(sp.type != DETERMINISTIC){
			if(cum_diag && (model.mode == INF || model.mode == EXT)){
				ss << "<TRANSDISTPROB>" << endl;
					
				for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
					ss << replace_arrow(sp.tra_gl[tr].name) << ":";
					for(auto i = 0u; i < H_BIN; i++){
						if(i != 0) ss << "|";
						ss << ssp.cum_prob_dist[tr][i];
					}
					ss << endl;
				}
				ss << endl;
			}
		}
	}
	
	auto j = 0u; while(j < model.derive.size() && model.derive[j].time_dep == false) j++;
	if(j < model.derive.size()){
		auto dir_out = part.dir_out;
		
		ss << "<DERIVED>" << endl;
		for(auto i = 0u; i < model.derive.size(); i++){
			const auto &der = model.derive[i];
			const auto &out = dir_out[i];
			
			if(der.time_dep == true){
				ss << der.name;
				if(der.dep.size() == 0){
					ss << "," << out.value_str[0] << endl;
				}
				else{
					ss << endl;
					ss << "  ";
					for(auto k = 0u; k < der.dep.size(); k++){
						if(k != 0) ss << ",";
						ss << der.dep[k].index_with_prime;
					}
					ss << ",Value" << endl;
						
					for(auto j = 0u; j < der.eq.size(); j++){
						ss << "  ";
						for(auto k = 0u; k < der.dep.size(); k++){
							const auto &dp = der.dep[k];
							auto m = (unsigned int)(j/dp.mult)%dp.list.size();
							if(k != 0) ss << ",";
							ss << dp.list[m];
						}
						ss << "," << out.value_str[j] << endl;
					}
				}
			}
		}
	}
	
	if(model.trans_tree || model.trans_tree_output){     // Outputs the phylogenetic tree
		ss << "<TRANSTREE>" << endl;
		//if(part.inf_node.size() == 0) emsg(" zero");
		for(const auto &in : part.inf_node){
			auto name = get_ind_name(part.species[in.p].individual[in.i],ind_key,hash_ind);
			
			ss << name << "|" << model.calc_t(in.tdiv_start) << "|";	
			
			auto n_from = in.from.node;
			if(n_from == ENTER_INF || n_from == OUTSIDE_INF){
				if(n_from == ENTER_INF) ss << "ENT|";
				else ss << "OUT|";
				auto num = part.inf_origin[in.from.index].mut_num;
				if(num == UNSET) ss << "NA";
				else ss << num;
			}
			else{
				ss << n_from << "|" << in.from.index;
			}
			
			for(const auto &iev : in.inf_ev){
				ss << ",";
				switch(iev.type){
				case INFECT_OTHER: ss << "INF"; break;
				case GENETIC_OBS: ss << "OBS"; break;
				}
				
				ss << "|" << iev.index << "|" << model.calc_t(iev.tdiv) << "|";
				if(iev.mut_num == UNSET) ss << "NA";
				else ss << iev.mut_num;
			}
			ss << endl;
		}
		ss << endl;
	}
	
	return ss.str();
}


/// Gets the name of an individual 
string Output::get_ind_name(const Individual &ind, vector <string> &ind_key, Hash &hash_ind) const
{
	auto name = ind.name;
	if(use_ind_key){
		auto vec = hash_ind.get_vec_string(name);
		auto id = hash_ind.existing(vec);
		if(id == UNSET){
			id = ind_key.size();
			ind_key.push_back(name);
			hash_ind.add(id,vec);
		}
		name = tstr(id);
	}
	
	return name;
}


/// Generate test to indicate an infection
void Output::infection_info(const IndInfFrom &iif, unsigned int p, const Particle &part, stringstream &ss, vector <string> &ind_key, Hash &hash_ind) const
{
	if(iif.p != UNSET){
		ss << "[";
		switch(iif.p){
		case ENTER_INF: ss << "ENT_INF"; break; 
		case OUTSIDE_INF: ss << "OUT_INF"; break;
		default:
			{
				auto pp = iif.p;
				if(pp != p) ss << model.species[pp].name << "|";
				ss << get_ind_name(part.species[pp].individual[iif.i],ind_key,hash_ind);
			}
			break;
		}
		ss << "]";
	}
}


/// Generates the final output files
string Output::generate_state_head(const vector <string> &ind_key) const
{
	stringstream ss;
	
	if(use_ind_key){	
		ss << "{" << endl;
		ss << "  # Time divisions" << endl;
		ss << "  timepoint " << model.details.t_start << ":" <<  model.details.dt << ":" << model.details.t_end << endl;
		
		auto out_fl = false;
		for(auto &par : model.param){ if(par.spline_outside) out_fl = true;}
		if(out_fl == true){
			ss << "  # Spline out of range" << endl;
			for(auto &par : model.param){
				if(par.spline_outside){
					ss << "  spline-out " << par.name << " ";
					const auto &dep = par.dep;
					
					const auto &list = dep[dep.size()-1].list;
					for(auto k = 0u; k < list.size(); k++){
						if(k != 0) ss << ",";
						ss << list[k];
					}
					ss << endl;
				}
			}
		}
		
		if(ind_key.size() > 0){
			ss << "  # Individual index" << endl;
			for(auto i = 0u; i < ind_key.size(); i++){
				ss << "  " << i << ":" << ind_key[i] << endl;
			}
		}
		ss << "}" << endl << endl;
	}
	return ss.str();
}


/// Generates values from parameter vector
vector < vector <double> > Output::param_value_from_vec(const Particle &pa) const 
{

	auto param_val = model.get_param_val(pa);
	//cout << "PRINT" << endl;
	//model.print_param(param_val);
		
	model.add_tvreparam(param_val,pa.param_val_tvreparam);

	const auto &val = param_val.value;
	vector < vector <double> > value;
	
	value.resize(model.param.size());
	for(auto th = 0u; th < model.param.size(); th++){
		const auto &par = model.param[th];
		if(par.trace_output || par.state_output){
			value[th].resize(par.N,UNSET);
			if(par.variety == DYNAMIC_PARAM){
				auto j = find_in(model.dynamic_param,th);
				if(j == UNSET) emsg("Could not find dynamic param");
				value[th] = model.decompress_vec(pa.param_val_dynamic[j]);
			}
			else{
				if(par.variety != CONST_PARAM){
					for(auto j = 0u; j < par.N; j++){
						const auto &er = par.element_ref[j];
						auto ind = er.index;
						if(ind != UNSET){
							if(er.cons){
								value[th][j] = par.constant.value[ind];
							}
							else{
								const auto &ele = par.element[ind];
								auto k = ele.param_vec_ref;
								if(k != UNSET) value[th][j] = val[k];
							}
						}
					}
				}
			}
		}
	}

	if(val.size() != model.param_vec.size()) emsg("param_val the wrong size");
	
	if(false){
		for(auto th = 0u; th < model.param.size(); th++){
			const auto &par = model.param[th];
			cout << par.name << endl;
			if(value[th].size() == 0) cout << " Not value" << endl;
			else{
				for(auto j = 0u; j < par.N; j++){
					cout << value[th][j]  << ",";
				}
				cout << " va" << endl;
			}
		}
	}
	
	const auto &precalc = param_val.precalc;
	
	// Fills in any unset values
	for(auto th = 0u; th < model.param.size(); th++){
		const auto &par = model.param[th];
		if(par.trace_output){
			for(auto j = 0u; j < par.N; j++){
				if(value[th][j] == UNSET){	
					if(par.element_ref[j].index != UNSET){
						auto val = par.get_value(j);
						if(val != UNSET){
							value[th][j] = val;
						}
						else{
							auto eq = par.get_eq_ref(j);
							if(eq != UNSET){		
								value[th][j] = model.eqn[eq].calculate_param(precalc);
							}
						}
					}
				}
			}
		}
	}
	
	return value;
}


/// Generates parameters values from those already stored in the parameter
vector < vector <double> > Output::param_value_from_value() const 
{
	vector < vector <double> > value;
	
	value.resize(model.param.size());
	for(auto th = 0u; th < model.param.size(); th++){
		const auto &par = model.param[th];
		if(par.variety == CONST_PARAM){
			value[th].resize(par.N);
			for(auto i = 0u; i < par.N; i++) value[th][i] = par.get_value(i);
		}
	}

	return value;
}


/// Outputs a string version of parameters which are either constant or non-constant 
string Output::output_param(const vector < vector <double> > &value) const
{
	stringstream ss;
	
	for(auto th = 0u; th < model.param.size(); th++){
		const auto &par = model.param[th];
		
		if(par.state_output){
			auto pn = replace_arrow(par.name);
			pn = add_escape_char(pn);
			ss << "\"" << pn << "\"";
			if(par.dep.size() == 0){
				ss << "," << value[th][0] << endl;
			}
			else{
				ss << endl;
				ss << "  ";
				if(model.is_symmetric(par)){       // Outputs covariance matrix
					auto L = par.dep[0].list.size();
					for(auto i = 0u; i < L; i++){
						if(i != 0) ss << ",";
						ss << par.dep[0].list[i];
					}
					ss << endl;
					
					for(auto j = 0u; j < L; j++){ 
						ss << "  ";
						for(auto i = 0u; i < L; i++){
							if(i != 0) ss << ",";
							if(i < j) ss << ".";
							else ss << value[th][j*L+i]; 
						}
						ss << endl;
					}
				}
				else{
					for(auto k = 0u; k < par.dep.size(); k++){
						if(k != 0) ss << ",";
						ss << par.dep[k].index_with_prime;
					}
					ss << ",Value" << endl;
						
					for(auto j = 0u; j < value[th].size(); j++){
						if(model.par_ele_set(th,j)){
							ss << "  ";
							for(auto k = 0u; k < par.dep.size(); k++){
								const auto &dp = par.dep[k];
								auto m = (unsigned int)(j/dp.mult)%dp.list.size();
								if(k != 0) ss << ",";
								ss << dp.list[m];
							}
							ss << "," << value[th][j] << endl;
						}
					}
				}
			}
		}
	}
	/*
	const auto &like = part.like;
	ss << "L^markov," << like.markov << endl;
	ss << "L^non-markov," << like.nm_trans << endl;
	ss << "L^ie," << like.ie << endl;
	ss << "L^dist," << like.dist << endl;
	ss << "L^obs," << like.obs << endl;
	ss << "L^init," << like.init_cond << endl;
	ss << "Prior," << like.prior << endl;
	*/
	
	ss << endl;
	
	return ss.str();
}


/// Gets the particles for a given chain and deletes from list
vector <Particle> Output::get_part_chain(unsigned int chain, vector <Particle> &part) const
{
	vector <Particle> part_ch;
	
	vector <unsigned int> hole;
	auto j = 0u;
					
	for(auto i = 0u; i < part.size(); i++){
		auto &pa = part[i];
		if(pa.chain == chain){
			part_ch.push_back(pa);
			clear_part(pa);
			hole.push_back(i);
		}
		else{
			if(j < hole.size()){
				part[hole[j]] = pa;
				clear_part(pa);
				hole.push_back(i);
				j++;
			}
		}
	}

	if(j < hole.size()){
		part.resize(part.size()-(hole.size()-j));
	}

	return part_ch;
}


/// Clears a particle
void Output::clear_part(Particle &pa) const
{
	pa.param_val_prop.clear();
	pa.species.clear();
	pa.dir_out.clear();
	pa.inf_origin.clear();
	pa.inf_node.clear();
}


/// Prints out observation events 
string Output::print_obs_data(unsigned int p, const vector <ObsData> &obs) const 
{
	stringstream ss;
	
	const auto &sp = model.species[p];
	
	ss << "Observations:" << endl;
	for(auto &ob : obs){
		const auto &claa =  sp.cla[ob.cl];
		
		ss << model.calc_t(ob.tdiv) << " ";
		switch(ob.type){
		case OBS_TRANS_EV: 
			ss << "OBS_TRANS_EV " << sp.obs_trans[ob.ref].name;
			break;

		case OBS_SOURCE_EV: 
			ss << "OBS_SOURCE_EV " << sp.obs_trans[ob.ref].name;
			break;

		case OBS_SINK_EV: 
			ss << "OBS_SINK_EV " << sp.obs_trans[ob.ref].name;
			break;
			
		case OBS_COMP_EV:
			{
				ss << "OBS_COMP_EV ";
				const auto &comp = claa.comp;
				if(ob.c_exact != UNSET){
					ss << comp[ob.c_exact].name;
				}
				else{				
					for(auto c = 0u; c < comp.size(); c++){
						auto eq = sp.obs_eqn[ob.obs_eqn_ref[c]];
						ss << comp[c].name << ":" << model.eqn[eq].te_raw;
					}
				}
			}
			break;
			
		default: emsg("event data not right:"+ob.type); break;
		}
		ss << "   ";
	}
	ss << endl << endl;
	
	return ss.str();
}


/// Prints information about individuals
void Output::print_individuals(unsigned int N, unsigned int p, const State &state) const
{
	const auto &sp = model.species[p];
	const auto &ssp = state.species[p];
	
	if(N == UNSET) N = sp.individual.size();
	
	for(auto i = 0u; i < N; i++){
		const auto &ind = sp.individual[i];
		
 		cout << endl << ind.name << " Individual" << endl;
		ssp.print_event("Ev",ssp.individual[i]);
		state.print_ev_data("Event Data",ind.ev,p);
		cout << print_obs_data(p,ind.obs);
	}
}


/// Sets diagnostics
void Output::set_diagnostics(unsigned int ch, string diag)
{
	Diagnostic di; di.ch = ch; di.te = diag;
	diagnostic_store.push_back(di);
}


/// Set proposal warning
void Output::set_proposal_warning(unsigned int ch, string te)
{
	if(te == "") return;
	Diagnostic di; di.ch = ch; di.te = te;
	proposal_warning_store.push_back(di);
}


/// Generates the final outputs
void Output::copy(string file)
{
	ofstream fout(file);
	check_open(fout,file);
	
	for(const auto &lr : lines_raw){
		fout << lr.st << endl;
	}
}


/// Sets up a store for the average of individual effects (used for prediction accuracies)
vector < vector < vector <Average> > > Output::setup_ie_average(bool &pred_acc_on) const
{
	vector < vector < vector <Average> > > ie_average;
	
	if(!(model.mode == INF || model.mode == EXT)) return ie_average;
		
	ie_average.resize(model.nspecies);
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		ie_average[p].resize(sp.nindividual_obs);
		if(sp.ind_effect.size() > 0){
			pred_acc_on = true;
			for(auto i = 0u; i < sp.nindividual_obs; i++){
				ie_average[p][i].resize(sp.ind_effect.size());
			}
		}
	}

	return ie_average;
}


/// Updates individual effect average
void Output::update_ie_average(vector < vector < vector <Average> > > &ie_average, const vector <Particle> &part) const
{
	for(const auto &pa : part){
		for(auto p = 0u; p < model.nspecies; p++){
			const auto &sp = model.species[p];
			const auto &psp = pa.species[p];
			for(auto i = 0u; i < sp.nindividual_obs; i++){
				const auto &ind = psp.individual[i];
				for(auto e = 0u; e < sp.ind_effect.size(); e++){
					auto &iea = ie_average[p][i][e];
					iea.av += ind.ie[e];
					iea.nav++;
				}
			}
		}
	}
}


// Checks if the genetics has converged or not
bool Output::genetic_not_converged(const vector <Particle> &part) const
{
	for(auto k = part.size()/2; k < part.size(); k++){
		auto &pa = part[k];
		const auto &tts = pa.trans_tree_stats;
		if(tts.genetic_obs_reached) return false;
	}

	return true;
}


/// Creates a simulation study plot
void Output::create_sim_study(string file, string content)
{
	ofstream fout(file);

	for(const auto &lr : lines_raw) fout << lr.st << endl;
	
	fout << "sim-study-data file=\"[[" << endl;
	fout << content << "]]\"" << endl;
}


/// Prints lines_raw to a file
void Output::print_lines_raw(string file, ofstream &fout) const
{
	fout.open(file);
	check_open(fout,file);

	fout << "# PROCESSED USING BICI " << bici_version << endl;
	for(const auto &lr : lines_raw){
		fout << lr.st << endl;
	}
}

		
/// Generates the final outputs
void Output::end(string file, unsigned int total_cpu)
{
	percentage_start(OUTPUT_PER,sup);
	
	if(com_op) cout << "<OUTPUTTING>" << endl;
	
	// Ensures one blank line at the end
	while(lines_raw.size() > 0 && lines_raw[lines_raw.size()-1].st == "") lines_raw.pop_back();
	lines_raw.push_back(new_lr(""));
	
	if(com_op == true){
		cout << "<<OUTPUT FILE>>" << endl;
		if(mpi.core == 0){
			cout << "# PROCESSED USING BICI " << bici_version << " ----- " << get_time_stamp() << endl;
			for(const auto &lr : lines_raw){
				cout << lr.st << endl;
			}
		}
	}

	ofstream fout;
	if(com_op == false && op()){
		print_lines_raw(file,fout);
	}

	if(!model.data_mode()){
		auto nchain = model.details.nchain;

		vector < vector < vector < vector <double> > > > param_samp;
		param_samp.resize(nchain);

		auto pred_acc_on = false;
		auto ie_average = setup_ie_average(pred_acc_on);
		
		for(auto ch = 0u; ch < nchain; ch++){
			auto frac = double(ch)/nchain;
			percentage(frac*25,100,sup);
			
			auto part = get_part_chain(ch,param_store);
		
	#ifdef USE_MPI	
			mpi.transfer_particle(part);
	#endif
		
			if(op() && part.size() > 0){
				number_part(part);
				output_trace(ch,part,param_samp,fout);
			}
		}
	
		percentage(25,100,sup);
		
		vector <string> final_warning;

		auto trans_diag_on = false; 
		if(model.mode == INF || model.mode == EXT) trans_diag_on = true;
	
		vector <string> trans_prob_name;
		double dt_max_est_min = LARGE;
		bool genetic_convergence = true;
		
		for(auto ch = 0u; ch < model.details.nchain; ch++){
			auto trans_diag = trans_diag_init(); 
		
			auto frac = double(ch)/nchain;
			percentage(25+frac*50,100,sup);

			auto part = get_part_chain(ch,state_store);

	#ifdef USE_MPI	
			mpi.transfer_particle(part);
	#endif

			if(op() && part.size() > 0){
				if(model.genetic_data.on){    // Looks for genetic convergence
					if(genetic_not_converged(part)) genetic_convergence = false;
				}
				
				if(false){  // Turned off because timestep error message not reliable
					for(const auto &pa : part){
						for(auto p = 0u; p < model.nspecies; p++){
							const auto &psp = pa.species[p];
							auto dt = psp.dt_max_est;
							if(dt < dt_max_est_min) dt_max_est_min = dt;
							
							for(const auto &tp : psp.trans_prob){
								auto name = model.species[p].cla[tp.cl].tra[tp.tr].name;
								if(trans_prob_name.size() >= TRANS_PROB_MAX) break;
								add_to_vec(trans_prob_name,name);
							}						
						}
					}
				}
			
				number_part(part);
				if(trans_diag_on){
					trans_diag_add(trans_diag,part); 
					output_trans_diag(ch,trans_diag,fout);
				}
					
				if(pred_acc_on) update_ie_average(ie_average,part);	
				output_state(ch,part,fout);
			}
		}
		
		if(!genetic_convergence){
			final_warning.push_back("Convergence of the phylogenetic tree may not have been acheived. Please check trace plots for the genetic observation likelihood.");
		}
				
		if(false){  // Turned off because timestep error message not reliable
			if(op()){		
				string err_msg;
				if(trans_prob_name.size() > 0){
					err_msg = "High transition rates mean that there is a potential for a finite time-step discretisation error. It is recommended that this model is run with a time-step below '"+tstr(dt_max_est_min,2)+"'. The following transitions are affected: ";
					err_msg += stringify(trans_prob_name);
					if(trans_prob_name.size() >= TRANS_PROB_MAX) err_msg += "...";
				}
			
				if(total_cpu >= 100 && dt_max_est_min > 5*model.details.dt){
					auto tmax = model.details.t_end-model.details.t_start;
					auto dt = dt_max_est_min;
					if(dt > tmax/10) dt = tmax/10;
					
					err_msg = "This is being run with a relatively small time-step. Analysis suggests it could be reliably run up to a time-step '"+tstr(dt,2)+"'.";
				}
				
				if(err_msg != "") final_warning.push_back(err_msg);
			}
		}
		percentage(75,100,sup);

	#ifdef USE_MPI	
		mpi.transfer_terminal_info(terminal_info);
	#endif

		if(op() && model.mode == INF){
			output_prop_info(fout);
		}
		percentage(85,100,sup);

		auto alg = model.details.algorithm;
		if(alg == PAS_MCMC || alg == ABC_SMC_ALG){
			auto part = get_part_chain(GEN_PLOT,param_store);
			
	#ifdef USE_MPI	
			mpi.transfer_particle(part);
	#endif
			
			if(op() && part.size() > 0){
				output_generation(part,fout);
			}
		}
		percentage(90,100,sup);

		auto alg_warn_flag = false;
		
		auto pro_warn_store = proposal_warning_store;
	#ifdef USE_MPI	
		mpi.transfer_diagnostic(pro_warn_store);
	#endif		
		for(const auto &wa : pro_warn_store){
			final_warning.push_back("Chain "+tstr(wa.ch)+": "+wa.te);
		}
		
		if(model.details.diagnostics_on){
			auto diagnostic = diagnostic_store;
		
	#ifdef USE_MPI	
			mpi.transfer_diagnostic(diagnostic);
	#endif

			if(op() && diagnostic.size() > 0){
				output_diagnostic(diagnostic,alg_warn_flag,fout);
			}
		}
	
		if(op() && (model.mode == INF || model.mode == EXT) && com_op == false){
			//if(op() && (model.mode == INF || model.mode == EXT)){
			output_param_statistics(param_samp,fout,final_warning);
		}
		
		if(pred_acc_on && op() && com_op == false){
			output_pred_acc(ie_average,fout);
		}
		
		output_add_ind_warning(final_warning);

		output_spline_out_warning(final_warning);
	
		for(const auto &der : model.derive){
			auto st = der.func.warn; 
			if(der.func.on && st != "") final_warning.push_back(st);
		}

		if(mpi.core == 0){ // Warnings for data out of range
			for(const auto &sp : model.species){
				for(auto warn : sp.data_warning){
					auto wa = warn;
					if(model.species.size() > 1) wa += "For species '"+sp.name+"': "+wa;
					final_warning.push_back(wa);
				}
			}
		}
		
		percentage_end(sup);
		
		if(op() && !(com_op && mpi.core != 0)){ // Stops repeated messages
			if(!sup){	
				for(auto te : final_warning) add_warning(te,fout);
				if(alg_warn_flag) add_warning("This run has generated algorithm warnings. Please check the diagnostic file(s) for details",fout);
			}
		}
	}
	else{
		percentage_end(sup);
	}
	
	if(com_op == true) cout << "<<END>>" << endl;
}


/// Outputs trace 
void Output::output_trace(unsigned int ch, const vector <Particle> &part, vector < vector < vector < vector <double> > > > &param_samp, ofstream &fout) const
{
	auto nchain = model.details.nchain;

	auto burn = 0u;
	const auto &de = model.details;
	switch(de.algorithm){
	case DA_MCMC: case PAS_MCMC: burn = double(de.sample*de.burnin_frac)/100; break;
	default: break;
	}

	string param_out;
	
	param_out += trace_init();
	
	if(model.mode == EXT){  // Adds any existing samples
		const auto &tab = model.param_samp_store[ch];
	
		auto spl = split(param_out,',');
		if(spl.size() != tab.ncol){
			emsg("Error loading previous parameter samples due to inconsistency with the model.");
		}			
	
		vector <unsigned int> stat_out_col;
		for(auto so : stat_out){
			string name;
			switch(so){
			case TT_N_ORIGIN: name = "N^origin"; break;
			case TT_N_INF: name = "N^infected"; break;
			case TT_UNOBS: name = "N^unobs"; break;
			case TT_N_MUT_TREE: name =  "N^mut-tree"; break;
			case TT_N_MUT_ORIGIN: name = "N^mut-origin"; break;
			case TT_TROOT: name = "t^root"; break;
			case TT_IPA: name = "α^IPA"; break;
			}
	
			auto c = find_in(tab.heading,name);
			if(c == UNSET) emsg("Could not find column");
			
			stat_out_col.push_back(c); 
		}
	
		for(auto r = 0u; r < tab.nrow; r++){
			param_out += stringify(tab.ele[r])+endli;
			
			auto s = number(tab.ele[r][0]);
			if(s == UNSET) emsg("Problem with unset");
			
			if(s >= burn){
				auto value = get_param_from_table_row(tab.ele[r],stat_out_col);
				param_samp[ch].push_back(value);				
			}
		}
	}

	for(const auto &pa : part){
		auto value = param_value_from_vec(pa);
		
		param_out += param_output(pa,value);
		
		if((model.mode == INF && pa.s >= burn) || model.mode == EXT){
			const auto &tts = pa.trans_tree_stats;
			for(auto so : stat_out){
				vector <double> vec;
				switch(so){
				case TT_N_ORIGIN: vec.push_back(tts.N_origin); break;
				case TT_N_INF: vec.push_back(tts.N_inf); break;
				case TT_UNOBS: vec.push_back(tts.N_unobs); break;
				case TT_N_MUT_TREE: vec.push_back(tts.N_mut_tree); break;
				case TT_N_MUT_ORIGIN: vec.push_back(tts.N_mut_origin); break;
				case TT_TROOT: vec.push_back(tts.t_root); break;
				case TT_IPA: vec.push_back(tts.IPA); break;
				}
				value.push_back(vec);
			}
			
			param_samp[ch].push_back(value);				
		}
	}
	
	auto enc = compress_content(param_out);
	
	string param_out_file;

	if(sampledir != ""){
		param_out_file = get_file_name("param",ch,nchain,".csv"); 

		ofstream pout(sampledir+"/"+param_out_file);
		check_open(pout,param_out_file);
		pout << param_out;

		param_out_file = sampledir_rel+"/"+param_out_file;
	}
	else{  // Embeds output into file
		param_out_file = "[["+endli+param_out+"]]";
	}

	stringstream ss;
	switch(model.mode){
	case SIM:
		ss << "param-sim " << enc << "file=\"" << param_out_file << "\"" << endl;
		break;

	case INF: case EXT:
		ss << "param-inf chain=" << (ch+1) << " " << enc << " file=\""+param_out_file+"\"" << endl;
		break;
	
	case PPC:
		ss << "param-post-sim " << enc << " file=\"" << param_out_file << "\"" <<  endl;
		break;
	
	default: emsg("Should not be default12"); break;
	}
	ss << endl;
	
	if(com_op == true) cout << ss.str();
	else fout << ss.str();
}


/// Gets a file name based on a root and chain number 
string Output::get_file_name(string root, unsigned int ch, unsigned int nchain, string end) const
{
	auto name = root;
	if(ch != UNSET && ch != GEN_PLOT && nchain > 1 && model.mode != PPC) name += "_"+tstr(ch+1);
	name += end;
	
	return name;
}


/// Calculate the effective sample size for a list of numbers
string Output::get_effective_sample_size(vector <double> vec) const
{
	auto N = vec.size();
	
	double min = LARGE, max = -LARGE;
	for(auto i = 0u; i < N; i++) {
		auto val = vec[i];
		if(val < min) min = val;
		if(val > max) max = val;
	}
	if(min == max || N < 2) return "NA";
		
	auto av = 0.0, av2 = 0.0;
	for(auto s = 0u; s < N; s++){
		auto val = vec[s]; av += val; av2 += val*val;
	}
	auto num = av2/N - (av/N)*(av/N); if(num < 0) num = 0;
	auto mean = av/N, sd = sqrt(num);
	
	for(auto s = 0u; s < N; s++) vec[s] = (vec[s]-mean)/sd;
	
	auto sum = 1.0;
	for(auto d = 1u; d < N/2; d++){
		auto a = 0.0; for(auto s = 0u; s < N-d; s++) a += vec[s]*vec[s+d]; 
		auto cor = a/(N-d); if(cor < 0) break;
		sum += 2*cor;			
	}
	
	return tstr((unsigned int)(N/sum));
}	


/// Returns the Gelman-Rubin statistic
string Output::get_Gelman_Rubin_statistic(const vector < vector <double> > &cha) const
{
	auto C = cha.size();
	if(C == 0) return "no chain";
	if(C == 1) return "NA";
	
	auto N = cha[0].size();
	if(N == 0) return "no data";
		
	vector <double> mu(C), vari(C);
	
	{ // Checks to see if values along chain are all equal
		for(auto ch = 0u; ch < C; ch++){ 
			auto val_basic = cha[ch][0];
			auto i = 0u; while(i < N && cha[ch][i] == val_basic) i++;
			if(i == N) return "NA";
		}
	}
	
	auto muav = 0.0;
	for(auto ch = 0u; ch < C; ch++){ 
		auto valav = 0.0; for(auto i = 0u; i < N; i++) valav += cha[ch][i]/N;
		auto varr = 0.0; for(auto i = 0u; i < N; i++) varr += (cha[ch][i]-valav)*(cha[ch][i]-valav)/(N-1);
		mu[ch] = valav;
		vari[ch] = varr;
		muav += mu[ch]/C;
	}
	
	auto W = 0.0; for(auto ch = 0u; ch < C; ch++) W += vari[ch]/C;
	
	auto B = 0.0; for(auto ch = 0u; ch < C; ch++) B += (mu[ch]-muav)*(mu[ch]-muav)*N/(C-1);
	
	return tstr(sqrt(((1-1.0/N)*W + B/N)/W));
}


/// Generates parameter statistics
string Output::param_stat(unsigned int th, unsigned int i, const vector < vector < vector < vector <double> > > > &param_samp, vector <Warn> &ESS_warn, vector <Warn> &GR_warn) const
{
	auto nchain = param_samp.size();
	
	vector <double> vec;
	vector < vector <double> > cha;
	cha.resize(nchain);
	
	for(auto ch = 0u; ch < nchain; ch++){
		const auto &psch = param_samp[ch];
		for(auto s = 0u; s < psch.size(); s++){
			auto val = psch[s][th][i];
			vec.push_back(val);
			cha[ch].push_back(val);
		}
	}
	
	auto ESS = get_effective_sample_size(vec);
	auto GR = get_Gelman_Rubin_statistic(cha);
	
	auto ESS_num = number(ESS);
	if(ESS_num != UNSET && ESS_num < ESS_THRESH && th < model.param.size()){
		if(find_in(ESS_warn,th) == UNSET){
			Warn wa; wa.th = th; wa.num = ESS_num;
			ESS_warn.push_back(wa);
		}
	}			
	
	auto GR_num = number(GR);
	if(GR_num != UNSET && GR_num > GR_THRESH && th < model.param.size()){
		if(find_in(GR_warn,th) == UNSET){
			Warn wa; wa.th = th; wa.num = GR_num;
			GR_warn.push_back(wa);
		}
	}			
	
	auto stat = get_statistic(vec);
	
	stringstream ss;
	ss << "," << stat.mean << "," << stat.sd << "," << stat.CImin << "," << stat.CImax << "," << ESS << "," << GR;

	return ss.str();
}


/// Gets the Pearson correlation coefficient between two sets of measurements
double Output::get_correlation(const vector <double> &vecA, const vector <double> &vecB) const
{
	if(vecA.size() != vecB.size()) emsg("Cannot get correlation");
	
	auto avA = 0.0, avA2 = 0.0, avB = 0.0, avB2 = 0.0, avAB = 0.0;
	auto N = vecA.size();
	for(auto i = 0u; i < N; i++){
		auto valA = vecA[i], valB = vecB[i];
		avA += valA; avA2 += valA*valA;
		avB += valB; avB2 += valB*valB;
		avAB += valA*valB;
	}
	
	auto varA = avA2/N - (avA/N)*(avA/N);
	auto varB = avB2/N - (avB/N)*(avB/N);
	
	if(varA < TINY || varB < TINY) return 0;
	
	return (avAB/N - (avA/N)*(avB/N))/sqrt(varA*varB);
}


/// Outputs a table of parameter statistics
void Output::output_param_statistics(const vector < vector < vector < vector <double> > > > &param_samp, ofstream &fout, vector <string> &final_warning) const
{
	stringstream sss;
	
	sss << "name,mean,sd,CI min,CI max,ESS,GR" << endl;
	
	vector <Warn> ESS_warn, GR_warn;
	
	auto npar = model.param.size();
	
	for(auto th = 0u; th < npar; th++){
		const auto &par = model.param[th];
		
		if(par.trace_output){
			auto pn = add_escape_char(par.name);
			
			if(par.dep.size() == 0){	
				sss << "\"" << pn << "\"" << param_stat(th,0,param_samp,ESS_warn,GR_warn) << endl;
			}
			else{
				for(auto j = 0u; j < par.N; j++){
					sss << "\"" << pn << "_";
					for(auto k = 0u; k < par.dep.size(); k++){
						const auto &dp = par.dep[k];
						auto m = (unsigned int)(j/dp.mult)%dp.list.size();
						if(k != 0) sss << ",";
						sss << dp.list[m];
					}
					sss << "\"";
					sss << param_stat(th,j,param_samp,ESS_warn,GR_warn) << endl;
				}
			}
		}
	}

	// Outputs transmission tree statistics
	for(auto k = 0u; k < stat_out.size(); k++){
		sss << "\"";
		switch(stat_out[k]){
		case TT_N_ORIGIN: sss << "N^origin"; break;
		case TT_N_INF: sss << "N^infected"; break;
		case TT_UNOBS: sss << "N^unobs"; break;
		case TT_N_MUT_TREE: sss << "N^mut-tree"; break;
		case TT_N_MUT_ORIGIN: sss << "N^mut-origin"; break;
		case TT_TROOT: sss << "t^root"; break;
		case TT_IPA: sss << "α^IPA"; break;
		}
		sss << "\"";
		
		sss << param_stat(npar+k,0,param_samp,ESS_warn,GR_warn) << endl;
	}
	
	auto stat_table = sss.str();

	string stat_out_file;
	
	if(sampledir != ""){
		stat_out_file = "param-stats.csv";

		ofstream pout(sampledir+"/"+stat_out_file);
		check_open(pout,stat_out_file);
		pout << stat_table;

		stat_out_file = sampledir_rel+"/"+stat_out_file;
	}
	else{  // Embeds output into file
		stat_out_file = "[["+endli+stat_table+"]]";
	}
	
	stringstream ss;
	ss << "param-stats-inf file=\""+stat_out_file+"\"" << endl;
	ss << endl;
	
	if(com_op == true) cout << ss.str();
	else fout << ss.str();
	
	if(ESS_warn.size() > 0 || GR_warn.size() > 0){
		stringstream ss;
		
		ss << "MCMC diagnostics suggests it has not been run for long enough. ";
		if(ESS_warn.size() > 0){
			auto ESS_min = LARGE;
			for(const auto &wa : ESS_warn){ if(wa.num < ESS_min) ESS_min = wa.num;}
			
			double nsamp = model.details.sample;
			if(model.mode == EXT){
				const auto &ef = model.ext_factor;
				if(ef.percent) nsamp *= ef.value/100.0;
				else nsamp = ef.value;
			}
		
			auto sa = (unsigned int)(1.1*nsamp*double(ESS_THRESH)/ESS_min);
			
			ss << "An estimated " << sig_fig(sa,2) << " updates are required. ";
		}
		
		if(ESS_warn.size() > 0){
			string pte;
			for(const auto &wa : ESS_warn){
				if(pte != "") pte += ", ";
				pte += model.param[wa.th].full_name;
			}
			
			//ss << endl;
			if(ESS_warn.size() == 1) ss << "Parameter";
			else ss << "Parameters";
			ss << " below the " << ESS_THRESH << " ESS threshold: " << pte << ". ";
		}
		
		if(GR_warn.size() > 0){
			string pte;
			for(const auto &wa : GR_warn){
				if(pte != "") pte += ", ";
				pte += model.param[wa.th].full_name;
			}
			
			//ss << endl;
			if(GR_warn.size() == 1) ss << "Parameter";
			else ss << "Parameters";
		
			ss << " above the " << GR_THRESH << " GR threshold: " << pte << ". ";
		}
		
		final_warning.push_back(trim(ss.str()));
	}
}


/// Outputs a table of prediction accuracies
void Output::output_pred_acc(const vector < vector < vector <Average> > > &ie_average, ofstream &fout) const
{
	stringstream sss;

	sss << "\"IE\",\"Pred. acc.\",\"Individuals\"" << endl;
	
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		auto N = sp.nindividual_obs;
		
		vector < vector <unsigned int> > group;
		vector <string> group_name;
		
		{
			auto vec = get_list(N);
			group.push_back(vec);
			group_name.push_back("All ("+tstr(N)+")");
		}
		
		Hash hash;
		for(auto i = 0u; i < N; i++) hash.add(i,sp.individual[i].name);
				
		for(const auto &so : sp.source){
			if(so.cname == IND_GROUP_DATA){
				vector <unsigned int> vec;
				
				const auto &tab = so.table;
				for(auto r = 0u; r < tab.nrow; r++){
					auto i = hash.find(tab.ele[r][0]);
					if(i != UNSET) vec.push_back(i);
				}	
				
				if(vec.size() > 0){
					group.push_back(vec);
					group_name.push_back(so.name+" ("+tstr(vec.size())+")");
				}
			}
		}
				
		for(const auto &so : sp.source){
			if(so.cname == IND_EFFECT_DATA){
				
				auto e = 0u; while(e < sp.ind_effect.size() && sp.ind_effect[e].name != so.ie) e++;
				if(e == sp.ind_effect.size()){
					emsg("Cannot find individual effect");
				}
				
				vector <double> ie_true(N,UNSET);
			
				const auto &tab = so.table;
				for(auto r = 0u; r < tab.nrow; r++){
					auto i = hash.find(tab.ele[r][0]);
					if(i != UNSET){
						auto val = number(tab.ele[r][1]);
						if(val == UNSET) emsg("Problem with individual effect value '"+tab.ele[r][1]+"'");
						ie_true[i] = val;
					}
				}
				
				for(auto j = 0u; j < group_name.size(); j++){
					vector <double> vecA, vecB;
					for(auto i : group[j]){
						if(ie_true[i] != UNSET){
							const auto &iea = ie_average[p][i][e];
							if(ie_true[i] <= 0) emsg("IE must be positive");
							vecA.push_back(log(ie_true[i]));
							vecB.push_back(iea.av/iea.nav);
						}
					}
					
					auto pa = get_correlation(vecA,vecB);
					
					sss << so.ie << "," << pa << ",\"" << group_name[j] << "\"" << endl;
				}
			}
		}
	}
	
	auto stat_table = sss.str();

	string stat_out_file;
	
	if(sampledir != ""){
		stat_out_file = "pred-acc.csv";

		ofstream pout(sampledir+"/"+stat_out_file);
		check_open(pout,stat_out_file);
		pout << stat_table;

		stat_out_file = sampledir_rel+"/"+stat_out_file;
	}
	else{  // Embeds output into file
		stat_out_file = "[["+endli+stat_table+"]]";
	}
	
	stringstream ss;
	ss << "pred-acc-inf file=\""+stat_out_file+"\"" << endl;
	ss << endl;
	
	if(com_op == true) cout << ss.str();
	else fout << ss.str();
}
	

/// Outputs proposal information
void Output::output_prop_info(ofstream &fout) const
{
	auto nchain = model.details.nchain;
	
	if(prop_info_list.size() != prop_info_str.size()) emsg("String size not right");
	
	for(auto ch = 0u; ch < model.details.nchain; ch++){
		auto j = 0u; while(j < terminal_info.size() && terminal_info[j].ch != ch) j++;
		if(j != terminal_info.size()){
			const auto &ti = terminal_info[j];
		
			stringstream ss;
			ss << "covar_matrix";
			ss << "|";
			ss << ti.n << "|";
			ss << ti.n_start << "|";
			auto num = ti.n-ti.n_start;
			{
				auto N = ti.av.size();
				for(auto k = 0u; k < N; k++){
					if(k != 0) ss << ",";
					ss << ti.av[k]/num;
				}
				ss << "|";
				for(auto j = 0u; j < N; j++){
					for(auto k = 0u; k < N; k++){
						if(!(j == 0 && k == 0)) ss << ",";
						ss << ti.av2[j][k]/num - (ti.av[j]/num)*(ti.av[k]/num);
					}
				}
			}
			ss << "|";
			{
				auto N = ti.log_av.size();
				for(auto k = 0u; k < N; k++){
					if(k != 0) ss << ",";
					ss << ti.log_av[k]/num;
				}
				ss << "|";
				for(auto j = 0u; j < N; j++){
					for(auto k = 0u; k < N; k++){
						if(!(j == 0 && k == 0)) ss << ",";
						ss << ti.log_av2[j][k]/num - (ti.log_av[j]/num)*(ti.log_av[k]/num);
					}
				}
			}
			ss << endl;
		
			/*
			print_vector("av",ti.av);
			print_matrix("av2",ti.av2);
			print_vector("logav",ti.log_av);
			print_matrix("logav2",ti.log_av2);
			*/
			
			for(const auto &pi : ti.prop_info_store){
				auto j = 0u;
				while(j < prop_info_list.size() && prop_info_list[j] != pi.type) j++;
				if(j == prop_info_list.size()) emsg("could not find");
				
				ss << prop_info_str[j];
				ss << "|";
				for(auto k = 0u; k < pi.id.size(); k++){
					if(k != 0) ss << ",";
					auto va = pi.id[k];
					if(va != UNSET) ss << va;
				}
				ss << "|";
				ss << pi.value;
				ss << "|";
				for(auto k = 0u; k < pi.vec.size(); k++){
					if(k != 0) ss << ",";
					ss << pi.vec[k];
				}
				ss << endl;
			}
	
			auto content = ss.str();
			
			auto enc = compress_content(content);
	
			string file;
				
			if(sampledir != ""){
				file = get_file_name("prop-info",ch,nchain,".txt");  
		
				ofstream pout(sampledir+"/"+file);
				check_open(pout,file);
				pout << content;

				file = sampledir_rel+"/"+file;
			}
			else{  // Embeds output into file
				file = "[["+endli+content+"]]";
			}

			stringstream ss2;
			ss2 << "proposal-inf chain=" << (ch+1) << " " << enc << "file=\"" << file << "\"" << endl;
			ss2 << endl;
			
			if(com_op == true) cout << ss2.str();
			else fout << ss2.str();
		}
	}
}


/// Outputs state samples
void Output::output_state(unsigned int ch, const vector <Particle> &part, ofstream &fout) const
{
	auto nchain = model.details.nchain;
	
	string state_out;

	vector <string> ind_key;
	Hash hash_ind;
	for(const auto &pa : part) state_out += state_output(pa,ind_key,hash_ind);
	
	auto state_head = generate_state_head(ind_key);
	
	string state_out_file;

	auto content = state_head+state_out;
	
	auto content_st = content;

	auto enc = compress_content(content);
	
	if(sampledir != ""){
		state_out_file = get_file_name("state",ch,nchain,".txt"); 
		
		ofstream pout(sampledir+"/"+state_out_file);
		check_open(pout,state_out_file);
		pout << content;

		state_out_file = sampledir_rel+"/"+state_out_file;
	}
	else{  // Embeds output into file
		state_out_file = "[["+endli+content+"]]";
	}

	stringstream ss;
	switch(model.mode){
	case SIM:
		ss << "state-sim " << enc << "file=\"" << state_out_file << "\"" << endl;
		break;

	case INF: case EXT:
		ss << "state-inf chain=" << (ch+1) << " " << enc << "file=\""+state_out_file+"\"" << endl;
		break;
	
	case PPC:
		ss << "state-post-sim " << enc << "file=\"" << state_out_file << "\"" <<  endl;
		break;
	
	default: emsg("Should not be default12"); break;
	}
	ss << endl;
	
	if(com_op == true) cout << ss.str();
	else fout << ss.str();
}


/// Compresses output content
string Output::compress_content(string &content) const
{ 
	auto comp = model.details.compress;
	if(comp == ALWAYS_COMPRESS || (comp == AUTO_COMPRESS && sizeof(string)+content.length() > 1024*1024)){
		content = encode(content);
		return "compress=\"true\" ";
	}

	return "";
}

	
/// Outputs results for trans_diag
void Output::output_trans_diag(unsigned int ch, const vector <TransDiagSpecies> &trans_diag, ofstream &fout) const
{
	auto nchain = model.details.nchain;
	
	stringstream sstd;

	auto T = model.details.T;
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		if(sp.type != DETERMINISTIC && sp.tra_gl.size() > 0){
			if(model.nspecies > 1) sstd << "<SPECIES \"" << sp.name << "\">" << endl;
			const auto &exp_num = trans_diag[p].exp_num;
			auto n = trans_diag[p].n;
			for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
				sstd << replace_arrow(sp.tra_gl[tr].name)  << ":";
				for(auto ti = 0u; ti < T; ti++){
					if(ti != 0) sstd << ",";
					sstd << exp_num[tr][ti]/n;
				}
				sstd << endl;
			}
		}
	}
	
	auto trans_diag_out = sstd.str();
	
	auto enc = compress_content(trans_diag_out);
	
	string trans_diag_out_file;
	
	if(sampledir != ""){
		trans_diag_out_file = get_file_name("diagnostic/trans_diag",ch,nchain,".txt");  
	
		ofstream pout(sampledir+"/"+trans_diag_out_file);
		check_open(pout,trans_diag_out_file);
		pout << trans_diag_out;

		trans_diag_out_file = sampledir_rel+"/"+trans_diag_out_file;
	}
	else{  // Embeds output into file
		trans_diag_out_file = "[["+endli+trans_diag_out+"]]";
	}

	stringstream ss;
	ss << "trans-diag-inf chain=" << (ch+1) << " " << enc << "file=\"" << trans_diag_out_file << "\"" << endl;
	ss << endl;
	
	if(com_op == true) cout << ss.str();
	else fout << ss.str();
}


/// Adds an output warning
void Output::add_warning(string err_msg, ofstream &fout) const
{
	string line;
	
	switch(model.mode){
	case SIM: line = "warning-sim"; break;
	case INF: case EXT: line = "warning-inf"; break;
	case PPC: line = "warning-post-sim"; break;
	default: emsg("op problem"); break;
	}
	
	line += " text=\"[["+endli;
	line += err_msg+endli;
	line += "]]\""+endli+endli;
	
	if(com_op == true){
		cout << line;
	}
	else{
		cout << endl;
		display_warning(err_msg);
		cout << endl;
		fout << line;
	}
}

	
/// Outputs a warning if individuals are in the system but not explicitly added
void Output::output_add_ind_warning(vector <string> &final_warning) const
{
	for(const auto &sp : model.species){
		if(sp.type == INDIVIDUAL){
			string te = "";
			auto added = false;
			for(auto &ind : sp.individual){
				if(ind.ev.size() != 0){
					if(ind.ev[0].type == ENTER_EV) added = true;
					else{
						if(te.length() > 50){ te += "..."; break;}	
						if(te != "") te += ", ";
						te += "'"+ind.name+"'";
					}
				}					
			}
			
			if(added == true && te != ""){
				auto msg = "The following individuals are not explicitly added to the system (is this correct?): "+te;
				final_warning.push_back(msg);
			}
		}
	}
}
		

/// Outputs a warning if a spline is outside time range
void Output::output_spline_out_warning(vector <string> &final_warning) const
{
	string te = "";
	for(const auto &par : model.param){
		if(par.spline_outside_par){
			if(te != "") te += ", ";
			te += par.full_name;
		}
	}
	
	if(te != ""){
		final_warning.push_back("The following splines were truncated because they were outside the time range: "+te);
	}
}


/// Outputs information about generations (for PAS-MBP and ABC-SMC)
void Output::output_generation(const vector <Particle> &part, ofstream &fout) const
{
	string param_out;
			
	string content;
	for(const auto &pa : part){
		auto value = param_value_from_vec(pa);
		content += param_output(pa,value);
	}
	param_out += generation_average(trace_init(),content);

	auto enc = compress_content(param_out);

	string param_out_file;

	if(sampledir != ""){
		param_out_file = "diagnostic/generation.csv";

		ofstream pout(sampledir+"/"+param_out_file);
		check_open(pout,param_out_file);
		pout << param_out;

		param_out_file = sampledir_rel+"/"+param_out_file;
	}
	else{  // Embeds output into file
		param_out_file = "[["+endli+param_out+"]]";
	}

	stringstream ss;
	ss << "generation-inf " << enc << "file=\""+param_out_file+"\"" << endl;
	ss << endl;
	
	if(com_op == true) cout << ss.str();
	else fout << ss.str();
}


/// Outputs diagnostic information
void Output::output_diagnostic(const vector <Diagnostic> &diagnostic, bool &alg_warn_flag, ofstream &fout) const
{
	for(const auto &di :  diagnostic){
		auto content = di.te;
		
		if(begin_str(content,ALG_WARN)) alg_warn_flag = true;
		
		auto enc = compress_content(content);
		
		string diag_out_file;
	
		if(diagdir != ""){
			auto nchain = model.details.nchain;
			
			diag_out_file = get_file_name("info",di.ch,nchain,".txt");  

			ofstream pout(diagdir+"/"+diag_out_file);
			check_open(pout,diag_out_file);
			pout << content;

			diag_out_file = sampledir_rel+"/diagnostic/"+diag_out_file;
		}
		else{  // Embeds output into file
			diag_out_file = "[["+endli+content+"]]";
		}
		
		stringstream ss;
		ss << "diagnostics-inf chain=" << (di.ch+1) << " " << enc << "file=\""+diag_out_file+"\"" << endl;
		ss << endl;
		
		if(com_op == true) cout << ss.str();
		else fout << ss.str();
	}
}

			
/// Initialises structure for trans_diag observations
vector <TransDiagSpecies> Output::trans_diag_init() const
{
	auto T = model.details.T;

	vector <TransDiagSpecies> trans_diag;
	for(auto p = 0u; p < model.nspecies; p++){
		const auto &sp = model.species[p];
		
		TransDiagSpecies tdsp;
		tdsp.n = 0;
		tdsp.exp_num.resize(sp.tra_gl.size());
		for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
			tdsp.exp_num[tr].resize(T,0);
		}
		
		trans_diag.push_back(tdsp);
	}
	
	return trans_diag;
}


/// Adds results from particle onto h_bin
void Output::trans_diag_add(vector <TransDiagSpecies> &trans_diag, const vector <Particle> &part) const
{
	auto T = model.details.T;

	for(const auto &pa : part){
		for(auto p = 0u; p < model.nspecies; p++){
			const auto &sp = model.species[p];
			if(sp.type != DETERMINISTIC){
				const auto &exp_num = pa.species[p].exp_num; 
				auto &exp_num_add = trans_diag[p].exp_num;
						
				trans_diag[p].n++;
				for(auto tr = 0u; tr < sp.tra_gl.size(); tr++){
					for(auto ti = 0u; ti < T; ti++){
						exp_num_add[tr][ti] += exp_num[tr][ti];
					}
				}
			}
		}
	}
}	


/// Takes an average for each generation
string Output::generation_average(string head, string content) const
{
	auto head_col = split(head,',');
	auto ncol = head_col.size()-1;
	
	Hash hash_col;
	
	vector <string> g_st;
	vector < vector < vector <double> > > vec;
	auto lines = split(content,'\n');
	for(auto i = 0u; i < lines.size(); i++){
		auto col_val = split(lines[i],',');
		
		if(col_val.size() == ncol+1){
			auto g = col_val[0];
			auto j = hash_col.find(g);
			if(j == UNSET){
				j = vec.size();
				hash_col.add(j,g);
				vector < vector <double> > vec_add;
				vec_add.resize(ncol);
				vec.push_back(vec_add);
				g_st.push_back(g);
			}
		
			for(auto k = 0u; k < ncol; k++){
				auto va = number(col_val[1+k]);
				vec[j][k].push_back(va);
			}
		}
	}		
	
	stringstream ss;
	ss << head;
	for(auto j = 0u; j < vec.size(); j++){
		ss << g_st[j];
		for(auto k = 0u; k < ncol; k++){
			auto stat = get_statistic(vec[j][k]);
			ss << "," << stat.mean << "|" << stat.CImin << "|" << stat.CImax;
		}	
		ss << endl;
	}
	return ss.str();
}


/// Numbers particles (if they are unset)
void Output::number_part(vector <Particle> &part) const
{
	auto num = 1;
	for(auto &pa : part){
		if(pa.s == UNSET){ pa.s = num; num++;}
	}
}


/// Outputs the final cpu time
void Output::final_time(double cpu_time, double op_cpu_time) const 
{ 
	auto op_st = " ("+tstr((int)((op_cpu_time*100)/(cpu_time+TINY)))+"% outputting)";
	
	cout << endl << "Total CPU execution time: " << get_cpu_time(cpu_time) << op_st << endl;
}


/// Outputs the memory usage
void Output::final_memory_usage() const 
{
	auto mem_usage = get_mem_usage();
	auto mem = mem_usage.mem;
	//auto mem = memory_usage();

#ifdef USE_MPI	
	mpi.sum(mem);
#endif
	
	if(op()){
		auto per = (unsigned int)(100*mem/total_memory());
		cout << "Total memory consumption: " << mem_print(mem);
		cout << " (" << per << "% of computer)";
		//cout << " (peak in '" << mem_usage.name << "')";
		cout << endl; 
	}
}


/// Creates a unique file name from a root 
string Output::create_filename(string root)
{
	auto i = 1u;
	while(true){
		auto na = root;
		if(i != 1) na += tstr(i);
		na += ".csv";
		
		auto fl = false;
		for(auto fi : all_files){
			if(fi == na) fl = true;
		}
		
		if(fl == false){
			all_files.push_back(na);
			return na;
		}
		
		i++;
	}
	
	return "";
}

	
/// Inserts a new command into the BICI-script
void Output::insert_command(string name, unsigned int p, string insert_pl, string insert_bef, string line, string content, string file, bool &replace_data)
{
	// Saves file
	if(content != ""){
		if(datadir != ""){
			if(file == ""){
				auto spl = split(line,' ');
			
				file = create_filename(spl[0]);	
				line += " file=\""+file+"\"";
			}
				
			ofstream pout(datadir+"/"+file);
			check_open(pout,file);
			pout << content;
		}
		else{  // Embeds output into file
			line +=" file=\"[["+endli+content+"]]\"";
		}
	}
	
	// Finds where to insert
	auto li = UNSET;
	
	if(p != UNSET){
		const auto &sp = model.species[p];
		for(const auto &so : sp.source){
			if(so.name == name && so.cname == so.cname_raw){
				li = lr_find(so.line_num);
			
				replace_data = true;
			
				erase_command(li);
				break;
			}
		}
	}

	if(li == UNSET){
		li = 0; 
		while(li < lines_raw.size() && !begin_str(lines_raw[li].st,insert_pl)) li++;
		if(li == lines_raw.size()){
			li = 0; 
			while(li < lines_raw.size() && !begin_str(lines_raw[li].st,insert_bef)) li++;
			if(li < lines_raw.size()){
				if(li > 0) li--;
				if(li > 0 && trim(lines_raw[li-1].st) != ""){
					lines_raw.insert(lines_raw.begin()+li,new_lr(""));
					li++;
				}
				lines_raw.insert(lines_raw.begin()+li,new_lr(insert_pl));
				li++;
			}
			else lines_raw.push_back(new_lr(insert_pl));

			//lines_raw.insert(lines_raw.begin()+li,new_lr(""));	
			//li++;
		}
		else{
			auto li2 = li;
			while(li2 < lines_raw.size() && !begin_str(lines_raw[li2].st,insert_bef)) li2++;
			if(li2 < lines_raw.size()){
				li = li2;
				if(li > 0) li--;
				
				if(trim(lines_raw[li].st) == ""){
					while(li > 0 && trim(lines_raw[li].st) == "") li--;
					li++;
				}
			}
			else{
				li++;
			}
		}
		
		if(!(li+1 < lines_raw.size() && trim(lines_raw[li].st) == "" && trim(lines_raw[li+1].st) == "")){			
			lines_raw.insert(lines_raw.begin()+li,new_lr(""));
		}
		li++;
	}
	
	if(li < lines_raw.size() && trim(lines_raw[li].st) != ""){
		lines_raw.insert(lines_raw.begin()+li,new_lr(""));
	}		
	
	lines_raw.insert(lines_raw.begin()+li,new_lr(line));
}


/// Deletes a command at a particular location
void Output::delete_command(string name, unsigned int li, bool check)
{
	if(check){
		auto res = model.question("Delete '"+name+"'?");
		if(res == false){
			cout << "Terminated" << endl; 
			exit (EXIT_FAILURE);
		}
	}
	
	erase_command(lr_find(li));
}


// Deletes commands
void Output::delete_commands(string type, const vector <string> &list, bool no_question)
{
	vector <unsigned int> lines;
	
	for(const auto &lr : lines_raw){
		for(const auto &li : list){
			if(begin_str(lr.st,li+" ")){
				lines.push_back(lr.li);
				break;
			}	
		}
	}
	
	if(lines.size()	== 0){
		if(!no_question){
			cout << "There is no state or parameter information to clear." << endl; 
			exit (EXIT_FAILURE);
		}
	}
	else{
		if(!no_question){
			auto res = model.question("Are you sure you would like to clear "+type+" state and parameter information?");
			if(res == false){
				cout << "Terminated" << endl; 
				exit (EXIT_FAILURE);
			}
		}
		
		for(auto li : lines){
			erase_command(lr_find(li));
		}
	}
}


// Deletes commands
void Output::delete_lines(const vector <string> &list)
{
	vector <unsigned int> lines;
	
	for(const auto &lr : lines_raw){
		for(const auto &li : list){
			if(lr.st == li){
				lines.push_back(lr.li);
				break;
			}	
		}
	}
	
	for(auto li : lines){
		auto i = lr_find(li);
		lines_raw.erase(lines_raw.begin()+i);
	}
}


/// Gets the position of the next instance of a tag
TagRange Output::get_next_tag(unsigned int i, string tag) const
{
	auto len = tag.length();
	
	auto li = lines_raw[i].st;
	auto j=0u; 
	
	while(j < li.length()){
		while(j < li.length() && li.substr(j,len) != tag) j++;
		if(j < li.length()){
			j += len;
			while(j < li.length() && li.substr(j,1) == " ") j++;
			if(j < li.length()){
				if(li.substr(j,1) == "="){
					j++;
					while(j < li.length() && li.substr(j,1) == " ") j++;
					if(j < li.length()){
						if(li.substr(j,1) == "\""){
							j++;
							if(li.substr(j,2) == "[["){ // Multiline value
								auto i_end = i+1;
								while(i_end < lines_raw.size() && !(lines_raw[i_end].st.length() >= 3 && lines_raw[i_end].st.substr(0,3) == "]]\"")) i_end++;
								if(i_end == lines_raw.size()) emsg("Problem getting end bracket");
								TagRange tr;
								tr.start_li = i+1;
								tr.starti = 0;
								tr.end_li = i_end;
								tr.starti = 0;
								return tr;
							}
							else{        // Single value
								TagRange tr;
								tr.start_li = i;
								tr.starti = j;
								while(j < li.length() && li.substr(j,1) != "\"") j++;
								if(j < li.length()){
									tr.end_li = i;
									tr.endi = j;
									return tr;
								}
							}
						}
						else{  // Single value without quotation marks
							TagRange tr;
							tr.start_li = i;
							tr.starti = j;
							while(j < li.length() && li.substr(j,1) != " ") j++;
							tr.end_li = i;
							tr.endi = j;
							return tr;
						}
					}
				}
			}
		}
	}
	
	TagRange tr;
	tr.start_li = UNSET;
	return tr;
}


/// Gets the value for a tag
string Output::get_tag_value(const TagRange &tag) const
{
	if(tag.start_li != tag.end_li) emsg("multi line");
	auto st = lines_raw[tag.start_li].st;	
	return st.substr(tag.starti,tag.endi-tag.starti);
}


/// Changes the value in the file
void Output::change_sim_value(string param_name, double value)
{
	auto prop = get_param_prop(param_name);
	auto na = add_escape_char(prop.name);
	
	for(auto i = 0u; i < lines_raw.size(); i++){
		auto line = lines_raw[i].st;
		if(begin_str(trim(line),"param ") || begin_str(trim(line),"parameter ")){
			auto tag = get_next_tag(i,"name");
	
			if(tag.start_li == UNSET) emsg("Could not find parameter name");
			
			auto val = get_tag_value(tag);
			
			auto prop2 = get_param_prop(val);
			if(na == add_escape_char(prop2.name)){
				if(prop.dep.size() != prop2.dep.size()){
					run_error("Dependence on parameter '"+na+"' does not agree");
				}
		
				auto vtag = get_next_tag(i,"value");
				if(vtag.start_li == UNSET) vtag = get_next_tag(i,"constant");
				if(vtag.start_li == UNSET) emsg("Could not find value for parameter '"+na+"'");
					
				if(prop.dep.size() == 0){
					if(vtag.start_li != vtag.end_li) emsg("Parameter value should not be multiline");
					
					auto &st = lines_raw[vtag.start_li].st;
					st = st.substr(0,vtag.starti)+tstr(value)+st.substr(vtag.endi);
					return;
				}
				else{
					if(vtag.start_li == vtag.end_li) emsg("Parameter value should be multiline");
					for(auto i = vtag.start_li+1; i < vtag.end_li; i++){
						auto spl = split(lines_raw[i].st,',');
						auto d = 0u; while(d < prop.dep.size() && prop.dep[d] == remove_quote(spl[d])) d++;
						if(d == prop.dep.size()){
							spl[spl.size()-1] = "\""+tstr(value)+"\"";
							lines_raw[i].st = stringify(spl);
							return;
						}						
					}
				}
			}
		}
	}
	
	run_error("There is a problem changing the parameter value");
}


/// Profiles the memory using in output
void Output::profile_memory() const
{
	cout << "OUTPUT PROFILE" << endl;
	auto f = 100000.0/(1024*total_memory());
	//auto sum_min = 5.0/f;
	
	auto sum_tot = 0.0;
	
	{
		auto sum = 0.0;
		for(const auto &lr : lines_raw) sum += mem(lr.st)+sizeof(unsigned int);
		sum_tot += sum;
		cout << "lines_raw: " << (unsigned int)(sum*f) << endl;
	}
	
	{
		auto sum = 0.0;
		for(const auto &ps : param_store) sum += mem(ps);
		sum_tot += sum;
		cout << "param_store: " << (unsigned int)(sum*f) << endl;
	}
	
	{
		auto sum = 0.0;
		for(const auto &ps : state_store) sum += mem(ps);
		sum_tot += sum;
		cout << "state_store: " << (unsigned int)(sum*f) << endl;
	}
	
	{
		auto sum = 0.0;
		for(const auto &ds : diagnostic_store) sum += mem(ds.te)+sizeof(unsigned int);
		sum_tot += sum;      
		cout << "diagnostic_store: " << (unsigned int)(sum*f) << endl;
	}
	
	cout << sum_tot/1000000000.0 << " sum_tot   TOTAL:" << total_memory()/1000000 << "GB" << endl;
}

