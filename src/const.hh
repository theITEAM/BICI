/// Stores constant values used and enumerated types

// 45541 lines of code (15/11/24)
// 51000 lines of code (18/12/24)
// 56000 lines of code (16/05/25)
// 65634 lines of code (17/09/25)
// 81002 lines of code (25/02/26)
// 87660 lines of code (01/07/26)
// 103942 lines of code (11/12/26)


// 307 lines per day

#pragma once

#include <string>
#include <cmath>

using namespace std;

// This is set if compilation is done on windows
#ifdef _WIN64
  #define WINDOWS
#elif __linux
  #define LINUX
#elif __APPLE__
  #define MAC
#else
# error "Unknown compiler"
#endif

#ifdef MAC
const string default_file = "/tmp/BICI_files/init.bici";// This is used for Mac
#else
const string default_file = "Execute/init.bici";     // This is used for windows / linux
#endif

#define USE_MPI                                    // Sets if code can run in parallel

const bool linear_markov_value_speedup = true;

const string bici_version = "v0.95";                 // Sets the BICI version

const bool equation_check = false;                   // This independently checks that equations are correct
const bool debugging = false;                        // This turns on diagnostics (proposal.txt)
const bool testing = true;                           // Set to true for additional testing
const bool slow_check = false;                       // Additional checks which are slow
const bool check_lin = true;                         // Checks linearisation of equations 
const bool check_swap = false;                       // Used to check if new swap is working
const bool use_ind_key = true;                       // Determines if indindividual key
const bool print_diag_on = false;                    // Prints diagnostic statements to terminal
const bool cum_diag = true;                          // Cumulative probability diagnostic
const bool profiling = false;                        // Determines if memory profiling is done

const bool calc_para_speedup = true;                 // Speeds up by paralising calculation over time

const bool removeparamvec_speedup = true;            // Removes zeros from paramter vector

const bool simplify_eqn = true;                      // Simplifies equations (to speed up)

/************************** Enumerated values ******************************/

// Information from tags when BICI is run
enum TagType { CORE, OP, SAMP_TYPE, SEED, SIM_SEL, SPEC_FILE, TAG_UNSET };


// Different types of algorithm for simulation / inference
enum Algorithm { GILLESPIE, TAU, DA_MCMC, PAS_MCMC, MFA_ALG, ABC_ALG, ABC_SMC_ALG, ABC_MBP,  PMCMC, HMC };

// Different feature types in geoJSON files
enum FeatureType { POLYGON, MULTI_POLYGON, NO_FEATURE };

// Different types of equation
enum EqnType { SE, SP, THRESH, SE_TEST_AND_CULL, SP_TEST_AND_CULL, FRAC_TEST_AND_CULL, COMP_PROB, TRANS_PROB, BP, SOURCE_RATE, SOURCE_MEAN, TRANS_RATE, TRANS_MEAN, TRANS_NM_RATE, TRANS_NM_MEAN, TRANS_SHAPE, TRANS_SCALE, TRANS_CV, REPARAM, REPARAM_EQN, DIST, DERIVE_PARAM, DERIVE_EQN, DEFINE_EQN, SEQ_VAR, CONST_EQN, MUT_RATE, MODEL_CALC };

// Differetn restrictions placeed on equarions
enum EqnMode { PARAM_ONLY, PARAM_WITH_DEP, ALL, DERIVE_PARAM_MODE, DERIVE_MODE };

// Different types of species model
enum SpeciesType { POPULATION, INDIVIDUAL, DETERMINISTIC };  

// Determines if a compartment is infected or not
enum CompInfected { COMP_INFECTED, COMP_UNINFECTED, COMP_INFECTED_UNSET };

// Determines how infection status changes
enum TransInfectionType { TRANS_INFECTION, TRANS_RECOVERY, TRANS_INF_UNCHANGE };

// Different types of individuals
enum IndType { UNOBSERVED_IND, OBSERVED_IND };

// Different sources for individuals
enum IndSourceType { ADD_IND_SO, NOT_ADD_IND_SO, A_IND_SO, NOT_CREATE_IND };

// Different types of transition distribution
enum TransType { EXP_RATE, EXP_MEAN, EXP_RATE_NM, EXP_MEAN_NM, GAMMA, ERLANG, LOG_NORMAL, WEIBULL, PERIOD };

// Different ways individual factor can be changed
enum IndFacRateType { IND_EFF_MULT, IND_EFF_DIV, FIX_EFF_MULT, FIX_EFF_DIV };

// Different varieties of transition
enum TransVariety { NORMAL, SOURCE_TRANS, SINK_TRANS };

// Different modes of operation
enum Operation { SIM, INF, PPC, EXT, DATA_SIM, DATA_SHOW, DATA_DEL, DATA_CLEAR, SIM_STUDY_SETUP, SIM_STUDY_RESULT, COMPRESS, DECOMPRESS, MODE_UNSET };

// Different prior possibilities
enum PriorPos { INVERSE_PR, UNIFORM_PR, POWER_PR, EXP_PR, NORMAL_PR, GAMMA_PR, LOG_NORMAL_PR, BETA_PR, BERNOULLI_PR, FIX_PR, DIRICHLET_PR, MDIR_PR, MVN_DEFAULT_PR, MVN_NORM_LKJ_PR, MVN_UNIFORM_LKJ_PR, MVN_INV_WISH_PR, MVN_JEF_PR, MVN_UNIFORM_PR, MVN_COR_PR, UNSET_PR };
 
// Different possible command types
enum Command {SPECIES, CLASS, SET, CAMERA, COMP, COMP_ALL, TRANS, TRANS_ALL, CLONE, DATA_DIR, DESC, LABEL, BOX, DEFINE, PARAM, DERIVED, IND_EFFECT, FIXED_EFFECT, INIT_POP, ADD_POP, REMOVE_POP, ADD_IND, REMOVE_IND, MOVE_IND, FORCED_TRANS_IND_INF, INIT_POP_SIM, ADD_POP_SIM, REMOVE_POP_SIM, ADD_IND_SIM, REMOVE_IND_SIM, MOVE_IND_SIM, FORCED_TRANS_IND_SIM, TEST_AND_CULL_SIM, ADD_POP_POST_SIM, REMOVE_POP_POST_SIM, ADD_IND_POST_SIM, REMOVE_IND_POST_SIM, MOVE_IND_POST_SIM, FORCED_TRANS_IND_POST_SIM, COMP_DATA, TRANS_DATA,  TEST_DATA, POP_DATA, POP_TRANS_DATA, IND_EFFECT_DATA, SET_IND_EFFECT_SIM, SET_IND_EFFECT_INF, SET_IND_EFFECT_POST_SIM, IND_GROUP_DATA, GENETIC_DATA, WAIFW_DATA, IC_DATA, SIMULATION, INFERENCE, POST_SIM, SIM_PARAM, SIM_STATE, INF_PARAM, PROPOSAL_INFO, INF_PARAM_STATS, INF_PRED_ACC, INF_STATE, POST_SIM_PARAM, POST_SIM_STATE, INF_DIAGNOSTICS, INF_GEN, MAP, PARAM_MULT, TRANS_DIAG, SIM_WARNING, INF_WARNING, PPC_WARNING,

// These are not commands but varient used when loading data
TRANS_TIMERANGE_DATA,
EMPTY };

// Different types of time range used in transition data specification
enum TimeRange { ALL_TIME, SPEC_TIME, FILE_TIME };

// Types of filtering which can be done on a classification
enum FilterClaType { FILE_FILT, COMP_FILT };

// Types of observation model done in data
enum ObsModelType { NORMAL_PERCENT_OBSMOD, NORMAL_SD_OBSMOD, NORMAL_FILE_OBSMOD, POISSON_OBSMOD, NEGBIN_OBSMOD, NEGBIN_FILE_OBSMOD };

enum ObsModelVariety { NORMAL_OBS, POISSON_OBS, NEGBIN_OBS};

// Different coordinate type
enum Coord { CARTESIAN, LATLNG };

// Determines the result of a function
enum Result { SUCCESS, FAIL };

// Different types of column which can be loaded from data files
enum ColumnType { ID_COL, T_COL, TSTART_COL, TEND_COL, SNP_COL, GENOBS_COL, CL_PROB_COL, CL_ALL_COL, CL_ALL_PROB_COL, FROM_COL, TO_COL, INIT_POP_COL, ADD_POP_COL, REM_POP_COL, START_COL, END_COL, RESULT_COL, FILT_OBSPOP_COL, FILT_OBSPOPTRANS_COL, COMP_NAME_COL, START_COMP_COL, END_COMP_COL, POS_FLOAT_COL, ID_FROM_COL, ID_TO_COL };

// Different types of element in a table (this helps to spot errors in data tables)
enum ElementType { TEXT_EL, TIME_FLOAT_EL, FLOAT_EL, COMP_PROB_EL, COMP_PROB_NA_EL, COMP_EL, POS_FLOAT_PERCENT_EL, POS_INT_EL, POS_FLOAT_EL, ZERO_ONE_EL, POS_ZERO_FLOAT_EL, COMP_SOURCE_SINK_EL, COMP_ALL_EL, DIAG_TEST_EL, PRIOR_DIR_EL };

// Different types of warning
enum ErrorType { ERROR_FATAL, ERROR_WARNING };

// Different types of line element
enum GraphType { POINT_GT, LINE_GT, XERROR_GT, YERROR_GT, GRID_GT, VERT_LINE_GT};

// Different types of line
enum LineType { SOLID_LINE, DASH_LINE, DOTTED_LINE};

// Different types of point
enum PointType { CROSS_PT, PLUS_POINT};

// Different types of smoothing splines
enum SmoothType { NORMAL_SMOOTH, LOG_NORMAL_SMOOTH };

// Different varieties of parameter
enum ParamVariety { PRIOR_PARAM, REPARAM_PARAM, DIST_PARAM, CONST_PARAM, DYNAMIC_PARAM, UNSET_PARAM };

// Different types of text
enum TextType { NORMAL_TEXT, SUB_TEXT, SUP_TEXT };

// Different types of event
enum EventType { ENTER_EV, LEAVE_EV, MOVE_EV, NM_TRANS_EV, M_TRANS_EV };

// Different types of trigger events
enum SimTrigEventType { ENTER_SIM_EV, LEAVE_SIM_EV, MOVE_SIM_EV, NM_TRANS_SIM_EV, M_TRANS_SIM_EV, DATA_TRANS_SIM_EV, SOURCE_SIM_EV, INTERVENTION_SIM_EV, FORCED_TRANS_SIM_EV };

// Differnt types of event when doing simulation
enum TrigEventType { TRIG_OBS_TRANS_EV, TRIG_MOVE_EV, TRIG_LEAVE_EV };

// Different types of observation
enum ObsType { OBS_SOURCE_EV, OBS_TRANS_EV, OBS_SINK_EV, OBS_COMP_EV };

// Determines if parameter appears in the observation model 
enum ModelParam { OBS_MOD_PARAM, MOD_PARAM, MIXED_MOD_PARAM, UNSET_MOD_PARAM };

// Type of simulation study plot
enum SpecInfoType { TORNADO_PLOT, SCAN_PLOT, SCAN2D_PLOT, UNSET_PLOT};

// Different ways a parameter can affect likelihoods
enum AffectType { SPLINE_PRIOR_AFFECT, IEG_PRIOR_AFFECT, PRIOR_AFFECT, DIST_AFFECT, EXP_FE_AFFECT, MARKOV_VALUE_AFFECT, MARKOV_LIKE_AFFECT, NM_TRANS_AFFECT, NM_TRANS_BP_AFFECT, NM_TRANS_INCOMP_AFFECT, OMEGA_AFFECT, EXP_IE_AFFECT, LIKE_IE_AFFECT, INDFAC_INT_AFFECT, MARKOV_POP_AFFECT, LIKE_OBS_IND_AFFECT, LIKE_OBS_POP_AFFECT, LIKE_OBS_POP_TRANS_AFFECT, OBS_EQN_AFFECT, LIKE_UNOBS_TRANS_AFFECT, POP_DATA_CGL_TGL_AFFECT, LIKE_INIT_COND_AFFECT, PRIOR_INIT_COND_AFFECT, LIKE_GENETIC_PROCESS_AFFECT, GENETIC_VALUE_AFFECT, LIKE_GENETIC_OBS_AFFECT, IIF_W_AFFECT, POPNUM_IND_W_AFFECT, AFFECT_MAX };
//POP_AFFECT,

// Different proposal types  
enum PropType { PARAM_PROP, DIRECT_SAMPLE_PROP, LOG_PARAM_PROP, BERNOULLI_PROP, DET_PARAM_PROP, DET_LOG_PARAM_PROP, DET_BERNOULLI_PROP, DET_IC_POP_PROP, DET_IC_POPTOTAL_PROP, DET_IC_RESAMP_PROP, IND_EVENT_TIME_PROP, IND_EVENT_RESAMPLE_PROP, IND_MULTI_EVENT_PROP, IND_EVENT_ALL_PROP, IND_OBS_SAMP_PROP, IND_OBS_RESIM_PROP, IND_OBS_RESIM_SINGLE_PROP, IND_UNOBS_RESIM_PROP, IND_ADD_REM_PROP, IND_ADD_REM_TT_PROP, MBP_PROP, LOG_MBP_PROP, MBP_BERNOULLI_PROP, MBPII_PROP, MBP_IC_POP_PROP, MBP_IC_POPTOTAL_PROP, MBP_IC_RESAMP_PROP, INIT_COND_FRAC_PROP, IE_PROP, IE_VAR_PROP, IE_COVAR_PROP, IE_VAR_CV_PROP, TRANS_TREE_PROP, LOCAL_TRANS_TREE_PROP, MAXIMISE_GEN_OBS_PROP, LOCAL_MAXIMISE_GEN_OBS_PROP,  TRANS_TREE_SWAP_INF_PROP, TRANS_TREE_SWAP_INF_EV_PROP, TRANS_TREE_SWAP_INF_EV_PROP2, TRANS_TREE_MUT_PROP, TRANS_TREE_MUT_ORIGIN_PROP, TRANS_TREE_MUT_SAMPLE_PROP, TRANS_TREE_MUT_LOCAL_PROP, POP_ADD_REM_LOCAL_PROP, POP_MOVE_LOCAL_PROP, POP_IC_LOCAL_PROP, POP_END_LOCAL_PROP, POP_SINGLE_LOCAL_PROP, POP_IC_PROP, POP_IC_SWAP_PROP, PAR_EVENT_FORWARD_PROP, PAR_EVENT_FORWARD_SQ_PROP,PAR_EVENT_BACKWARD_SQ_PROP, IND_LOCAL_PROP, CORRECT_OBS_TRANS_PROP, IND_OBS_SWITCH_ENTER_SOURCE_PROP, IND_OBS_SWITCH_LEAVE_SINK_PROP };

// Different types of annealing stratregy
enum AnnealType { ANNEAL_NONE, ANNEAL_SCAN, ANNEAL_POWERAUTO, ANNEAL_LOGAUTO, ANNEAL_POWER };

// Different state timers
enum Timer { IND_TIMER, IND_POP_UPDATE_TIMER, UPDATE_SAMPLER_TIMER, CHECK_TIMER, DERIVE_TIMER,DERIVE_PRECALC_TIMER, SIM_CALC_POPNUM, SIM_PRECALC, SIM_POPIND, SIM_UPDATE, SIM_CHECK, SIM_NEXTPOP, SIM_MARKOV, SIM_LIKE, SIM_ITERATE, SIM_TEMP1, SIM_TEMP2, TEMP1, TEMP2, TEMP3, TIMER_MAX };

// Different output timers
enum OutTimer { PARAM_OUTPUT, STATE_OUTPUT, OUTTIMER_MAX };

// Different check timers 
enum CheckTimer { CHECK_TRANS_NUM, CHECK_DEP_PARAM, CHECK_REF, CHECK_MARKOV, CHECK_NM, CHECK_LIKE, CHECK_SPLINE, CHECK_PRIOR, CHECK_POP, CHECK_POPCOMB, CHECK_CPOP, CHECK_IE, CHECK_POP_LIKE, CHECK_MAPS, CHECK_EV_OBS, CHECK_OBS_LIKE, CHECK_IC, CHECK_LIN, CHECK_GEN,CHECK_POP_IND, CHECK_ADD_REM, CHECK_RANGE, CHECK_SIMP, CHECK_POP_IND_GENTIC, CHECK_PRECALC, CHECK_FINAL_LI_WRONG, CHECK_PARA_SPEEDUP, CHECK_MARKOV_DIV, CHECK_MARKOV_VALUE_DIF, CHECK_PRECALC_DIF,CHECK_MAX};

const vector <string> check_name = { "CHECK_TRANS_NUM", "CHECK_DEP_PARAM", "CHECK_REF", "CHECK_MARKOV", "CHECK_NM", "CHECK_LIKE", "CHECK_SPLINE", "CHECK_PRIOR", "CHECK_POP", "CHECK_POPCOMB", "CHECK_CPOP", "CHECK_IE", "CHECK_POP_LIKE", "CHECK_MAPS", "CHECK_EV_OBS", "CHECK_OBS_LIKE", "CHECK_IC", "CHECK_LIN", "CHECK_GEN", "CHECK_POP_IND", "CHECK_ADD_REM", "CHECK_RANGE", "CHECK_SIMP", "CHECK_POP_IND_GENTIC", "CHECK_PRECALC", "CHECK_FINAL_LI_WRONG", "CHECK_PARA_SPEEDUP", "CHECK_MARKOV_DIV", "CHECK_MARKOV_VALUE_DIF", "CHECK_PRECALC_DIF", "CHECK_MAX"};

// Different proposal timers
enum PropTimer { PROP_TIMER, PARAM_RESAMPLE_TIMER, PARAM_IE_TIMER, PARAM_POP_TIMER, PARAM_TIMEDEP_TIMER, PARAM_CALC_TIMER, PROPTIMER_MAX };

// Different state species timers
enum StateSpeciesTimer { UP_MARKOV, SORT, ITER, CHECK, SSP_TEMP1, SSP_TEMP2, STSP_TIMER_MAX};

// INIT_POP_FIXED means init pop has been specified in the data file
// INIT_POP_DIST means a distribution has been specified in the data file
// INIT_POP_NONE means that no prior had been added to the initial population
// Only those individuals mentioned in the data enter
// (It doesn't mean there is no population)
enum InitPopType { INIT_POP_FIXED, INIT_POP_DIST, INIT_POP_NONE };

// Different types of result when changing initial conditions
enum ICResult { IC_SUCCESS, IC_FAIL, IC_ZERO };

// Determines how updates are done for non-markovian events
enum NmUpdate { UPDATE_NO_TIME, UPDATE_TIME, UPDATE_IND, NO_UPDATE };
 
// Different genetic characters
enum GenChar { A_CH, C_CH, T_CH, G_CH };
 
// Different infection node event type
enum InfEventType { INFECT_OTHER, GENETIC_OBS };
 
// Different events for trans_tree_swap_inf_ev_proposal 
enum BranchEvType { START_SI, BRANCH_SI, SHIFT_IND_SI, GENETIC_OBS_SI}; 
 
// Different types of genetic change
enum TransTreeChaType { TRANS_TREE_FAIL, NO_TRANS_TREE_CHANGE, REGRAFT_NODE, REGRAFT_GEN_OBS_MAX, ADD_NODE, REM_NODE };

// Determines if information used for a regraft is stored (for checking reverse transitions)
enum RegraftStore { REGRAFT_NO_STORE, REGRAFT_STORE, REGRAFT_RETRIEVE }; 

// Different type of regrafting connector
enum RegraftConnect { RG_ADD_END, RG_ADD_MID, RG_ORIGIN };

// Determines if it is a 3d sampler or a 2d sampler
enum RegraftSamplerType { REGRAFT_1D_SAMPLER, REGRAFT_2D_SAMPLER };

// Determines how from and add are connected to the inf_node network
enum ConType { FROM_CON_ADD_CON, FROM_CON_ADD_UNCON, FROM_UNCON_ADD_CON, FROM_UNCON_ADD_UNCON };

// Different types of tree regrafting
enum RegraftType { NORMAL_REGRAFT, REGRAFT_WITH_OBS, REGRAFT_WITH_OBS2, REGRAFT_WITH_OBS3, ORIGIN_REGRAFT, UNCHANGED_REGRAFT, REGRAFT_NOT_NEEDED };

// Different types observation (RG_OBS1 corresponds to REGRAFT_WITH_OBS etc...)
enum RegraftObsType { RG_OBS, RG_OBS2, RG_OBS3, RG_NOT_SET};

// Different local changes to a population model
enum LocalChangeType { REMOVE_EVENT, ADD_EVENT, REMOVE_IC, ADD_IC, ADD_C_IC, REMOVE_C_IC };

// Different type of non-Markovian update
enum NMUpdateType { NM_EVENT_STORE, NM_INCOMP_STORE };

// Determines is a branching probability is unset, set or derived
enum BpType { BP_UNSET, BP_SET, BP_DERIVED };
 
// Different directions of update for joint transition mean / event time proposals
// SQ refers to proposals which squash other transitions
enum Direction { FORWARD, FORWARD_SQ, BACKWARD_SQ };
 
// Different ways to restore state after an individual change
enum BackType { REMOVE_LI_MARKOV, ADD_LI_MARKOV, POP_DATA_NUM, LI_OBS_POP, POP_DATA_CGL, POP_TRANS_DATA_NUM, LI_OBS_POP_TRANS, LI_OBS_IND, TI_INDFAC, DLI_INDFAC, DIF_INDFAC, LI_MARKOV, OBS_TRANS_EQN_NUM, VALUE_MARKOV, IND_COND_VAL, CPOP_ST, TRANS_MEAN_ST, LI_MARKOV_POP, TRANS_NUM, LI_MARKOV_POP_SINGLE, LI_OBS_POP_TRANS_SINGLE, POP_TRANS_DATA_NUM_SINGLE, POP_TRANS_DATA_TGL};

// Different ways restore population after an individual change
enum BackPopType { POP_NUM_T, PREF_ST, PO_ST};

// Different ways of doing individual update
enum UpdateType { UP_SINGLE, UP_MULTI, UP_NOLIKE };

// Used in locally swapping events sequences for individuals
enum TrSwapType { ENTER_SW, SOURCE_SW, SINK_SW, TRANS_SW, LEAVE_SW, MOVE_SW };

// Used in locally swapping events sequences for individuals
enum EventLoc { DO_NOTHING_LOC, NEW_EVENT_LOC, OLD_EVENT_LOC, OBS_LOC };

// Used in locally swapping events sequences for individuals
enum CompRUpType { SINGLE_BRANCH_UP, SINGLE_CALCALL_UP, MARKOV_COMPR_UP, MARKOV_CALCALL_UP, NM_CALCALL_UP, NO_UP };

// Used in locally swapping events sequences for individuals
enum Modify { MULT_MOD, DIV_MOD };

// Different selections for how  individual updates are done (ALL_SAMP for everything)
enum SampType { LOCAL_SAMP, SAMP_SAMP, SIM_SAMP, SIM_CL_SAMP, ALL_SAMP };

// Different types of genetic data
enum GenDataType { SNP_DATA, MATRIX_DATA };

// Different ways in which local mutation are update on tree
enum GenBranchUpdate { OBS_GEN_UPDATE, SINGLE_BRANCH, TWO_BRANCH1, TWO_BRANCH2, TWO_BRANCH3,  TWO_BRANCH4, TWO_BRANCH5, TWO_BRANCH6, ORIGIN_GEN_UPDATE, GEN_UPDATE_MAX };
   
// Different modes when reading in state samples (for PPC)
enum InfStateMode { MODE_NODE, MODE_PARAM, MODE_PHYLO, MODE_DERIVE, MODE_INITIAL, MODE_POPCHANGE, MODE_TIMEPOINT, MODE_TRANS, MODE_INDIVIDUAL, MODE_TRANSDISTPROB };

// Sets direction of local event proposals
enum LocalDir { LOCAL_FORWARD, LOCAL_REVERSE };

// Sets different bound types on observation probabilities
enum BoundType { LOWER_BOUND, LOWER_UPPER_BOUND, NO_BOUND };

// Sets diffent distribution for displaying text
enum DistText { NORM_TE, LOGNORM_TE, WEIBULL_TE, GAMMA_TE, BETA_TE, NEGBINO_TE, BERN_TE, EXP_RATE_TE, EXP_MEAN_TE, POIS_TE, PERIOD_TE, INVERSE_TE, UNIFORM_TE, POWER_TE};

// Different quantities
enum DistQuant { SD_QU, CV_QU, MEAN_QU, NORM_MEAN_QU, SHAPE_QU, SCALE_QU, ALPHA_QU, BETA_QU, P_QU, BERNP_QU, RATE_QU, EXP_MEAN_QU, POIS_QU, TIME_QU, POS_MIN_QU, POS_MAX_QU};

// Different percentage measures
enum PercentType { LOAD_PER, INIT_PER, RUN_PER, RUN_GEN_PER, ANNEAL_PER, OUTPUT_PER, SIM_PER, GEN_DATA_PER};

// Different types of derived function
enum DerFuncType { RN, RNE, RNC, GT, GTE, GTC, DF_UNSET};
 
// Equation types 
enum EqItemType { LEFTBRACKET, RIGHTBRACKET, FUNCDIVIDE, ADD, TAKE, MULTIPLY, DIVIDE, REG, PARAM_INDEX, PARAMETER, SPLINE, POP_INDEX, POPNUM, POPNUMTIME, TIME, IE, ONE, ZERO, FE, NUMERIC, EXPFUNC, SINFUNC, COSFUNC, LOGFUNC, POWERFUNC, THRESHFUNC, UBOUNDFUNC, STEPFUNC, MAXFUNC, MINFUNC, ABSFUNC, SQRTFUNC, SIGFUNC, TINT, INTEGRAL, DERIVE, REG_FAC, REG_PRECALC, REG_PRECALC_TIME, SINGLE, SUM, POPCOMB, POPCOMBTIME, PARAMVEC, SPLINEREF, CONSTSPLINEREF, NOOP};

enum PreEqItemType { PRE_PARAMVEC, PRE_SPLINEREF, PRE_CONSTSPLINEREF, PRE_REG, PRE_REGTIME, PRE_ONE, PRE_ZERO, PRE_NUMERIC, PRE_TIME};

// Different types of spline
enum SplineType { LINEAR_SPL, SQUARE_SPL, CUBICPOS_SPL, CUBIC_SPL};

// Different ways in which equations are added to precalculation
//enum PrecalcAddType { PRECALC_ALL, PRECALC_STOP_COMBINE_MULT, PRECALC_PARAM_ONLY};

// Different quantities which can be loaded into a parameter
enum LoadParamType { VALUE_LOAD, PRIOR_SPLIT_LOAD, DIST_SPLIT_LOAD, FACW_LOAD};

// Different results from MCMC proposal;
enum PropResult { ACCEPT, ACCEPT50, REJECT, ACCEPT_SMALL, ACCEPT50_SMALL, REJECT_SMALL};

//Different type of data
enum DataSourceType { SIM_DATA, INF_DATA, POST_SIM_DATA};
	
// Different types of optimisation
enum Optimise { SPEED, MEMORY, AUTO_OPTIMISE};

// Specifies different statistics to output
enum StatOut { TT_N_ORIGIN, TT_N_INF, TT_UNOBS, TT_N_MUT_TREE, TT_N_MUT_ORIGIN, TT_TROOT, TT_IPA};	
	
// Different types of parameter
enum ParamType { PARAM_NORMAL, PARAM_DERIVE, PARAM_DEFINE, PARAM_PRESET};
	
enum Compress { ALWAYS_COMPRESS, NEVER_COMPRESS, AUTO_COMPRESS};

enum IndInfectType { IND_INFECT, IND_INFECTED, IND_RECOVERY};
	
enum InterventionType { TEST_AND_CULL_INT};

enum PostSimParamType { PS_SAMPLE, PS_MEAN, PS_MEDIAN};

enum MEUpdate { FULL_ME_UPDATE, NOPOP_ME_UPDATE, NO_ME_UPDATE};

enum CalcError { NO_ERROR, DIV_BY_ZERO_ERROR, LOG_NEG_ERROR, SQRT_NEG_ERROR};

enum DynamicType { BIN_THRESH, BIN_MIN_MAX, BIN_THRESH_DIST, BIN_MIN_MAX_DIST, BIN_THRESH_REGION, BIN_MIN_MAX_REGION, BIN_THRESH_EQN, BIN_MIN_MAX_EQN}; 

enum StoreType { POPNUM_STORE, POPCOMBW_STORE, POPCOMB_STORE,EXP_FE_STORE, EXP_IE_STORE, OMEGA_STORE, IE_STORE, IE_COVAR_STORE};

enum TotalObsType { EVENT_TOTAL, OBS_TOTAL, ILLEGAL_TRANS_TOTAL};

enum TransNormDistType { EXP_DIST, NORM_DIST};

enum ParamDirectSampleType { MARKOV_RATE_DS, MARKOV_MEAN_DS, MARKOV_POP_RATE_DS, MARKOV_POP_MEAN_DS, EXP_RATE_NM_DS, EXP_MEAN_NM_DS, GAMMA_MEAN_DS, GAMMA_CV_DS, ERLANG_MEAN_DS, LOG_NORMAL_MEAN_DS, LOG_NORMAL_CV_DS, WEIBULL_SCALE_DS, NOT_SET_DS}; 

/************************** Numeric constants ******************************/

const auto ERR_MSG_MAX = 5u;                      // The maximum number of error messages

const auto CODE = 99999989u;                      // Value above which is a non-numeric number
const auto UNSET = 99999990u;                     // Indicates an unset number
const auto USINT_MAX = 4294967295u;               // Largest number of unsigned int
const auto HASH_MULT = 7919u;                     // Number used to randomise hash table 
const auto HASH_NUM_MAX = 100000001u;             // The maximum number a hash number can go up to 
const auto HASH_ENLARGE_SIZE = 4u;                // Factor hash table enlarges 
const auto HASH_OCC_THRESH = 0.5;                 // Threshold above which hash table enlarges
const auto UNSET_LIST = USINT_MAX-1;              // Used in operator lists 
const auto CUT_LIST = USINT_MAX-2;                // Used to represent cut out of list
const auto OP_MAX = USINT_MAX-10;                 // Maximum number of operators

const auto TORNADO_NUM = 20u;                     // Number of simulation done for tornado plot
const auto UNSET_WILD = 99999980.0;               // Indicates an unset wildcard "*"
const auto UNSET_F = 99999990.0;                  // Floating point unset

const auto ALL_TIME_STEP = 99999970u;             // Used to represent all time steps
const auto TIME_VAR = 99999971u;                  // Indicates time variable t (used in eqnations)
const auto DIST_MATRIX = 99999972u;               // Distance matrix
const auto IDEN_MATRIX = 99999973u;               // Identity matrix
const auto DEN_VEC = 99999974u;                   // Density vector
const auto RDEN_VEC = 99999975u;                  // Relative density vector

const auto OUTSIDE_INF = 99999992u;               // Stands for outside infection
const auto ENTER_INF = 99999993u;                 // Stands for entering infection
const auto FIND_IIF = 89999993u;                  // Detemines that the infecting individual needs to be found     
const auto BP_FROM_OTHERS = 99999994u;            // Branch probability is calculated from others
const auto GEN_PLOT = 99999995u;                  // Used for a generation plot
const auto LOG_HALF = log(0.5);                   // Logs of 0.5
const auto FRAC_COR_UNUSED = 0.33;                // Fraction of samples not used in calculating cor.

const auto SPECIES_MAX = 100u;                    // Maximum number of species

const auto NODE_MAX_DIST = 3u;                    // Maximum number of nodes for a local node move

const auto LINK_CV_THRESH = 0.3;                  // CV threshold for linking for multi-event
const auto LINK_WEIBULL_SHAPE = 3.7;              // Shape thresh for linking for multi-event

const auto ESS_THRESH = 200.0;                    // Threshold for ESS statistic
const auto GR_THRESH = 1.01;                      // Threshold for GR statistic

const auto N_DISTGRID = 20u;                      // Determines how fine the distance grid should be

const auto REGRAPFT_SAMPLER_DIV = 4u;             // How fine the divisions are for regrapf sampler
const auto REGRAPFT_SAMPLER_NCOR = 20u;           // How many correlation divisions are used   
const auto REGRAPFT_SAMPLER_NVAR = 50u;           // How many variance divisions are used 
const auto REGRAPFT_SAMPLER_LOGVAR_MIN = -2.0;    // The minimum value for variance  
const auto REGRAPFT_SAMPLER_LOGVAR_MAX = 3.0;     // The maximum value for variance 
const auto REGRAFT_HASH_SHIFT = 1000;             // Used for generating hash number
const auto REGRAFT_HASH_MULT = 2*REGRAFT_HASH_SHIFT;
const auto REGRAFT_START_SEARCH_MAX = 10u;        // Used to speed up sampling 
const auto REGRAFT_THRESH = 0.9999;               // Threshold used for sampling
const auto REGRAPH_SAMPLER_MIN = 10u;             // Minimum number of elements in sampler

const auto DIRECT_ITER_PROB = 0.6;                // For direct sampling this sets the probability of an iterative proposal
const auto DIRECT_ITER_LOOP = 20u;                // Number of loops for direct sampling

const auto MEM_FRAC_MAX = 0.8;                    // Maximum fraction of memory usable
const auto MEM_FREE_MIN = 0.1;                    // Minimum fraction of memory available
const auto SIM_TRY_MAX = 10000u;                  // Maximum tries simulating nm trans
const auto TFORM_MAX = 100000u;                   // Maximum number for tform lookup table
const auto CGC_MAX = 100000u;                     // Maximum number for comp_global_convert
const auto EQ_POP_REF = 20u;                      // Store reference for population in eq
const auto IC_NUM_OPTIMUM = 100u;                 // Optimum number of events for IC local range
const auto RATE_RECOMMEND = 0.25;                 // Sets recommented wait (for warning)
const auto ADDREM_NUM_OPTIMUM = 5u;               // The optimum number for add/rem local
const auto TRANS_PROB_MAX = 4u;                   // Maximum number of trans time warnings
const auto WIN_UPDATE_ADAPT = 0.99;               // Rate of adaptation for win (local proposals)
const auto END_LOCAL_ADAPT = 0.99;                // Controls the rate of adaptation for end local
const auto LOOP_ADD_REM_LOCAL = 10u;              // Number of add/rem local changes
const auto LOOP_MOVE_LOCAL = 10u;                 // Number of move local changes
const auto LOOP_IC_LOCAL = 10u;                   // Number of initial condition local changes
const auto LOOP_IC = 10u;                         // Number of initial condition changes
const auto LOOP_IC_SWAP = 10u;                    // Number of initial condition swap changes
const auto LOOP_END_LOCAL = 10u;                  // Number of end local changes
const auto LOCAL_MOVE_RANGE = 0.1;                // The range over which local moves are made
const auto LOCAL_SINGLE_DIV = 10u;                // Number of divisions for local single updates
const auto IND_SAMP_THRESH = 0.9;                 // Threshold for individual event sampler
const auto ADD_REM_IND_MAX = 20u;                 // Max number of inds to add/rem per proposal
const auto UPDATE_RATE_FAC = 0.9;                 // Determines how quickly rates are estimated  
const auto IND_LOCAL_TRANS_MAX = 2u;              // Max number of transition local change
const auto LI_WRONG = -100000.0;                  // Likelihood penalty for wrong observation
const auto GEN_OBS_WRONG = -10000.0;              // Likelihood penalty genetic obs not made
const auto COMP_NOISY_MAX = 10u;                  // When simulating noisy compartmental observations gives max number
const auto LOCAL_SMOOTH = 0.1;                    // Smoothing of transitions rate in local props
const auto PROP_SIM_NAC_INIT = 10u;               // Initial value for nac for ind sim prob 
const auto PROP_SIM_PROB_FADE = 0.98;             // Used for time fading of sim prob
const auto PROP_SIM_PROB_MIN = 0.05;              // Minimum probability for ind sim proposal

const auto TINY = 0.00000000001;                  // Used to represent a tiny number
const auto VTINY = 0.00000000000001;              // Used to represent a very tiny number
const auto VVTINY = 0.000000000000000000000001;   // Used to represent a very tiny number

const auto VALUE_PARAM = -0.3345654564;           // Used to represent selected param in simulation study
const auto VALUE_PARAM_X = -0.3345654565;         // Used to represent selected param_x in simulation study
const auto VALUE_PARAM_Y = -0.3345654566;         // Used to represent selected param_y in simulation study

const auto TRA_IND_SECTION = 20u;                 // Number of sections used in tra_ind
const auto TRA_IND_SEC_OFFSET = 10u;              // Number of sections used in tra_ind
const auto EFFECT_MAX = 10000000.0;               // Sets maximum value for effect
const auto EFFECT_MIN = 0.0000001;                // Sets minimum value for effect
const auto CLIP_MIN = 0.99*log(EFFECT_MIN);       // Clips minimum 
const auto CLIP_MAX = 0.99*log(EFFECT_MAX);       // Clips maximum 
const auto DIF_THRESH = 0.0000001;                // The threshold for a difference
const auto THRESH_EXPAND = 100.0;                 // Expands threshold for certain quantities
const auto DIF_THRESH_BURNIN = 0.001;             // The threshold during burnin
const auto RANGE_MIN = 50u;                       // Minimum number to calc M
const auto COR_MAX = 0.99;                        // Maximum correlation for individual effects
const auto VAR_MAX = 5.0;                         // Maximum variance for individual effect matrix
const auto VAR_MIN = 0.0;                         // Minimum variance for individual effect matrix
const auto ETA_DEFAULT = 1.2;                     // Default value for eta (in LKJ distribution)
const auto SD_DEFAULT = 2.0;                      // Default value for SD (in LKJ distribution)
const auto SD_VAR_MIN = VAR_MIN;                  // The minimum value for sd for covar matrix
const auto SD_VAR_MAX = 3.0;                      // The maximum value for sd for covar matrix
const auto ETA_MAX = 10.0;                        // The maximum value for eta in LKJ


const auto H_BIN = 10u;                           // Used for distributions in cumulative prob

const auto PHI_MIN = 0.001;                       // The minimum value for phi

const auto SMALLISH = 0.00001;                    // Used to represent quite a small number
const auto SMALL = 0.00001;                       // Used to represent a small number
const auto LARGE = 1000000000.0;                  // Used to represent a big number
const auto LARGISH = 10000.0;                     // Used to represent a pretty large number 
const auto ALPHA_ZERO = -0.000001;                // Used to represent a zero value for alpha in dirichlet
const int LARGE_INT = 1000000000;                 // Used to represent a big integer
const auto INFY = 1000000001.0;                   // Used to represent infinity
const auto UNDEF = 1000000002.0;                  // Used to represent undefined
const auto ALMOST_ONE = 0.9999999999999;          // Almost one   
const auto LOG_THRESH = 0.000000000000001;        // The threshold below which logs not calculated
const auto PROB_MOD = 0.001;                      // Avoids zero probability in local event props
const auto LOW_BOUND = 10*TINY;                   // The lower bound for observation probability
const auto UP_BOUND = 1-LOW_BOUND;                // The lower bound for observation probability
const auto OBS_COMP_MIN = VTINY;                  // Minimum value for observed compartment
const auto INF_INIT_NPARAM_SAMPLE = 20u;          // Number of parameter samples to set correlation matrix
const auto PROP_JOIN_COR_MIN = 0.7;               // The threshold corrlelation above which proposals join
const auto SEED_MAX = 10000u;                     // The maximum seed number

const auto UP_SI_SMALL = 0.0005;                  // Sets rate of adaptation for MCMC proposals

const auto TRUNC_MAX = 40u;                       // Truncates strings longer than this

const auto PHI_LIM = 1.0;                         // The final inverse temperature

const auto PROB_AC_THIN = 50;                     // How often acceptance probabilities are calculated
const auto CHECK_THIN = 20u;                      // Determines how often MCMC is checked
const auto SD_MIN = TINY;                         // The minimum value for sd
const auto SD_MAX = LARGE;                        // The maximum value for sd
const auto CV_MIN = 0.01;                         // The minimum value for cv
const auto CV_MAX = 10.0;                         // The maximum value for cv
const auto INV_MIN = VTINY;                       // The minimum value for inverse
const auto INV_MAX = LARGE;                       // The maximum value for inverse
const auto MVN_JEF_MIN = 0.001;                   // The minimum value for MVN Jeffreys prior
const auto MVN_JEF_MAX = 10.0;                    // The maximum value for MVN Jeffreys prior
const auto MEAN_MIN = VTINY;                      // The minimum for dist mean
const auto MEAN_MAX = LARGE;                      // The maximim for dist mean
const auto NORM_MEAN_MIN = -LARGE;                // The minimum for normal mean
const auto NORM_MEAN_MAX = LARGE;                 // The maximum for normal mean
const auto SCALE_MIN = TINY;                      // The minimum for dist scale
const auto SCALE_MAX = LARGE;                     // The minimum for dist scale
const auto SHAPE_MIN = 0.1;                       // The minimum for dist shape
const auto SHAPE_MAX = 100.0;                     // The maximum for dist shape
const auto ALPBETA_MIN = 0.01;                    // The minumum for alpha or beta
const auto ALPBETA_MAX = 100;                     // The minumum for alpha or beta
const auto LAM_MIN = 0;                           // The minimum value for poisson
const auto LAM_MAX = LARGE;                       // The maximum value for poisson
const auto EXP_MEAN_MIN = TINY;                   // Minimum mean for exponential
const auto TIME_MIN = TINY;                       // The minimum time
const auto RATE_MIN = TINY;                       // The minimum rate
const auto P_MIN = TINY;                          // The minimum probability
const auto P_MAX = 1-TINY;                        // The maximum probability

const auto PROP_REGRAFT_WITH_OBS2 = 0.33;          // Proportion of proposals using REGRAFT_WITH_OBS2
const auto PROP_REGRAFT_WITH_OBS3 = 0.33;          // Proportion of proposals using REGRAFT_WITH_OBS3

const auto CHAIN_NSIMINIT_DEFAULT = 20u;          // The default number of simulation used to initialise chain 
const auto SIM_NUM_DEFAULT = 1u;                  // The default simulation number
const auto PPC_NUM_DEFAULT = 200u;                // The default number of ppc simulations
const auto ALG_DEFAULT = DA_MCMC;                 // Default inference algorithm
const auto SEED_DEFAULT = 0u;                     // The default seed
const auto ANNEAL_POWER_DEFAULT = 4.0;            // Default annealing power
const auto ANNEAL_RATE_DEFAULT = 0.01;            // Rate at which annealing is done
const auto TI_DIV_MAX = 1000000u;                 // Maximum number of time divisions

const auto PARAM_OUTPUT_MAX_DEFAULT = 1000u;      // The default maximum number of tensor elements to be output
const auto INDMAX_DEFAULT = 20000u;               // The default maximum number of individuals
const auto BURNIN_FRAC_DEFAULT = 30.0;            // The default percentage burnin
const auto MCMC_SAMPLE_DEFAULT = 5000u;           // The default number of MCMC samples
const auto MCMC_OP_PARAM_DEFAULT = 1000u;         // The default number of output parameters
const auto MCMC_OP_STATE_DEFAULT = 200u;          // The default number of output states  
const auto MCMC_CHAIN_PER_CORE_DEFAULT = 1u;      // The default chains per core
const auto PAS_PART_PER_CORE_DEFAULT = 1u;        // The default particles per core
const auto PAS_GEN_UPDATE_DEFAULT = 1.0;          // The default updates per generation percent  

const auto ABC_SAMPLE_DEFAULT = 1000u;            // The default number of ABC samples
const auto ABC_ACFRAC_DEFAULT = 0.1;              // The default acceptance fraction for ABC
const auto ABCSMC_ACFRAC_DEFAULT = 0.5;           // The default acceptance fraction for ABCSMC
const auto ABCSMC_KERNEL_DEFAULT = 0.5;           // The default kernel size for ABCSMC 
const auto ABCSMC_GEN_DEFAULT = 5u;               // The number of generations for ABCSMC

const auto UPDATE_PROP_PROB = 10u;                // Sets how often the propsal prob is updated
const auto PROPOSAL_PROB_LIM = 0.05;              // The minimum probability for proposal
const auto PROP_LOCAL_W = 0.33;                   // The weight given to local proposals
const auto PROP_MBPII_W = 0.5;                    // The weight given to MBPII
const auto PROP_MBPIC_W = 0.5;                    // The weight give to MBP IC 
const auto POP_SI_LIM = 0.5;                      // Minimum proposal size when changing integer populations

const auto NEXT_IND_EVENT_DIV = 100u;             // Number of divisions next_event divided into

# define MM_PI  3.14159265358979323846            // Value for pi

const auto PERCENT_STEP = 2.5;                    // Percentage per dot in running bar

const vector <unsigned int> factori = {1,1,2,6,24};// Fatorial N! for first 5 numbers

/************************** Text constants ******************************/

const vector <string> alphabet = {"a","b","c","d","e","f","g","h","i","j","k","l","m","n","o","p","q","r","s","t","u","v","w","x","y","z"};

const string chnotallowed = "\"$&~#\\→";          // Character not allowed in equations
const string notparam_list = "+-*×/0123456789.{}<>〈〉() $′→;";   // Sets not a parameter character
const string paramend_list = "+-*×/|.{<>〈〉}[] $"; // Sets characters which end parameter
const string name_notallow = "|\"*×_ {<>〈〉}[]()=~′→;$&#\\";// Character not allowed in names
const string fe_char = "μ";                       // Character used for fixed effect parameter
const auto name_ch_max = 40;                      // Maximum number of characters allowed
const string endli = "\n";
const string dist_matrix_name = "D";              // The name of a distance matrix
const string iden_matrix_name = "δ";              // The name of identity matrix
const string iden_matrix_name2 = "\\delta";       // The name of identity matrix
const string density_name = "DEN";                // The name of density vector
const string rdensity_name = "RDEN";              // The name of the relative density vector

const auto density_kernel_max = 4u;               // Sets the maximum radius when calculating density
const string RN_name = "RN";                      // The name of rep. number function
const string RNE_name = "RNE";                    // The effective rep number function
const string RNC_name = "RNC";                    // The computational rep number function
const string GT_name = "GT";                      // The basic generation time
const string GTE_name = "GTE";                    // The effective generation time function
const string GTC_name = "GTC";                    // The computational generation time function
const string ALG_WARN = "ALGORITHM WARNINGS";

const string OUT_SIM_BANNER = "# OUTPUT SIMULATION";
const string OUT_INF_BANNER = "# OUTPUT INFERENCE";
const string OUT_POST_SIM_BANNER = "# OUTPUT POSTERIOR SIMULATION";
const string INF_BANNER = "# INFERENCE DATA";
const string PARAM_BANNER = "######################## PARAMETERS";

const vector < vector <string> > reserved_param = {{"t","time"},
												{dist_matrix_name,"the distance matrix"},
												{iden_matrix_name,"the identity matrix"},
												{iden_matrix_name2,"the identity matrix"},
												{density_name,"the density vector"},
												{rdensity_name,"the relative density vector"},
												{RN_name,"the reproduction number"},
												{RNE_name,"the reproduction number"},
												{RNC_name,"the reproduction number"},
												{GT_name,"the generation time"},
												{GTE_name,"the generation time"},
												{GTC_name,"the generation time"}
};

// Checking for Σ and ∫ is done differently in c++ because it uses two characters
const string sigma = "Σ";  
const string tint = "∫";  

const string unobserved_str = "Unobserved";       // Name for unobserved 

const string missing_str = ".";                   // Determines a missing quantity
const string not_alive_str = "!";                 // Denotes individul not alive

const string err_mess = "Please correct these errors and rerun.";
const string err_mess_sing = "Please correct this error and rerun.";
const vector <string> must_term_str = { "simulation","sim","inference","inf","posterior-simulation","post-sim"};

const vector< vector <string> > escape_char {{"\\alpha","α"},{"\\beta","β"},{"\\gamma","γ"},{"\\Gamma","Γ"},{"\\delta","δ"},{"\\Delta","Δ"},{"\\epsilon","ε"},{"\\zeta","ζ"},{"\\eta","η"},{"\\Eta","Η"},{"\\theta","θ"},{"\\Theta","Θ"},{"\\iota","ι"},{"\\kappa","κ"},{"\\lambda","λ"},{"\\Lambda","Λ"},{"\\mu","μ"},{"\\nu","ν"},{"\\xi","ξ"},{"\\Xi","Ξ"},{"\\omicron","ο"},{"\\pi","π"},{"\\Pi","Π"},{"\\rho","ρ"},{"\\sigma","σ"},{"\\tau","τ"},{"\\upsilon","υ"},{"\\phi","φ"},{"\\Phi","Φ"},{"\\chi","χ"},{"\\psi","ψ"},{"\\Psi","Ψ"},{"\\omega","ω"},{"\\Omega","Ω"},{"\\sum","Σ"},{"\\int","∫"}};
	
// These lists are used to read and write proposal information
const vector <PropType> prop_info_list = { PARAM_PROP,DIRECT_SAMPLE_PROP,LOG_PARAM_PROP,BERNOULLI_PROP,DET_PARAM_PROP,DET_LOG_PARAM_PROP,DET_BERNOULLI_PROP,DET_IC_POP_PROP,DET_IC_POPTOTAL_PROP,DET_IC_RESAMP_PROP,MBP_PROP,LOG_MBP_PROP,MBP_BERNOULLI_PROP,MBPII_PROP,MBP_IC_POP_PROP,MBP_IC_POPTOTAL_PROP,MBP_IC_RESAMP_PROP,IND_ADD_REM_PROP,IE_PROP,IE_VAR_PROP,IE_COVAR_PROP,IE_VAR_CV_PROP,POP_ADD_REM_LOCAL_PROP,POP_IC_LOCAL_PROP,POP_END_LOCAL_PROP,POP_SINGLE_LOCAL_PROP,POP_IC_PROP,POP_IC_SWAP_PROP,TRANS_TREE_MUT_LOCAL_PROP,IND_EVENT_TIME_PROP,IND_EVENT_RESAMPLE_PROP,IND_MULTI_EVENT_PROP,IND_EVENT_ALL_PROP,IND_OBS_RESIM_PROP,IND_OBS_SAMP_PROP,IND_OBS_RESIM_SINGLE_PROP};

// This must match prop_info_list
const vector <string> prop_info_str = {"param","direct-sample","log-param","bernoulli","param (determinisitic)","log-param (determinisitic)","bernoulli (determinisitic)","ic_pop (determinisitic)","ic_poptot (determinisitic)","ic_resamp (determinisitic)","mbp","log-mbp","bernoulli_mbp","mbpII","mbp_ic_pop","mbp_ic_poptot","mbp_ic_resamp","ind_add_rem","ie","ie_var","ie_covar","ie_var_cv","pop_add_rem_local","pop_ic_local","pop_end_local","pop_single_local","pop_ic","pop_ic_swap","trans_tree_mut_local","ind_event_time","ind_resample_event","ind_multi_event","ind_event_all","ind_obs_resim","ind_obs_samp","ind_obs_resim_single"};
 
	
/************************** Object constants ******************************/

struct EqnInfo {
	EqnInfo(EqnType ty, EqnMode mo, bool obs) { type = ty; mode = mo; obs_model = obs;}
	EqnType type;
	EqnMode mode;
	bool obs_model;
};

const vector <EqnInfo> eqn_types = { 
EqnInfo(MUT_RATE,PARAM_ONLY,true),
EqnInfo(SEQ_VAR,PARAM_ONLY,true),
EqnInfo(SE,PARAM_ONLY,true),
EqnInfo(SP,PARAM_ONLY,true),
EqnInfo(COMP_PROB,PARAM_ONLY,true),
EqnInfo(TRANS_PROB,PARAM_ONLY,true),
EqnInfo(BP,PARAM_WITH_DEP,false),
EqnInfo(SOURCE_RATE,ALL,false),
EqnInfo(SOURCE_MEAN,ALL,false),
EqnInfo(TRANS_RATE,ALL,false),
EqnInfo(TRANS_MEAN,ALL,false),
EqnInfo(TRANS_NM_RATE,ALL,false),
EqnInfo(TRANS_NM_MEAN,ALL,false),
EqnInfo(TRANS_SHAPE,ALL,false),
EqnInfo(TRANS_SCALE,ALL,false),
EqnInfo(TRANS_CV,ALL,false),
EqnInfo(REPARAM,PARAM_ONLY,false),
EqnInfo(DIST,PARAM_ONLY,false),
EqnInfo(DERIVE_EQN,DERIVE_MODE,false),
EqnInfo(DEFINE_EQN,ALL,false),
EqnInfo(REPARAM_EQN,ALL,false),
EqnInfo(MODEL_CALC,PARAM_ONLY,true)
};
