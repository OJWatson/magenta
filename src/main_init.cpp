//
//  magenta
//  main_init.cpp
//
//  Created: OJ Watson on 06/12/2015
//	Most recent edits: OJ on 10/03/2017
//
//  Distributed under the MIT software licence
//
//  Further details (if any) of this set of functions can be found in the corresponding header file.
//
// ---------------------------------------------------------------------------




//#include <RcppArmadillo.h>
#include <iostream>
#include "person.h"
#include <chrono>
#include <functional>
#include "util.h"

// using namespace std;
// using namespace Rcpp;

// Create universe structure for all important variables
struct Universe {
  // Human storage
  std::vector<Person> population;
  std::vector<double> psi_vector;
  std::vector<double> zeta_vector;
  std::vector<double> pi_vector;
  // Mosquito storage
  std::vector<Mosquito> scourge;
  // Parameter storage
  Parameters parameters;
};

// ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
// START: MAIN
// ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
//' Creates initial model simulation using paramter list provided
//'
//' @param param_list parameter list generated with \code{Param_List_Simulation_Init_Create}
//' @return list with ptr to model state and loggers describing the current model state
//' @export
// [[Rcpp::export]]
Rcpp::List Simulation_Init_cpp(Rcpp::List param_list)
{
  
  // Initialise parameters object
  Parameters parameters;
  parameters.g_identity_id = 0;
  
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  // START: UNPACKING PARAMETERS
  //----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  
  // Grab these R parameters first so that they are used in the initialisation
  parameters.g_N = Rcpp::as<unsigned int>(param_list["N"]);
  
  // Unpack the R equilibirum state parameter list object and barcode object
  Rcpp::List eqSS = param_list["eqSS"];
  Rcpp::List barcode_list  = param_list["barcode_list"];
  Rcpp::List spatial_list  = param_list["spatial_list"];
  Rcpp::List housekeeping_list = param_list["housekeeping_list"];
  Rcpp::List drug_list = param_list["drug_list"];
  Rcpp::List nmf_list = param_list["nmf_list"];
  Rcpp::List vector_adaptation_list = param_list["vector_adaptation_list"];
  Rcpp::List core_parameter_list = param_list["core_parameter_list"];
  
  // Un pack housekeeping parms
  parameters.g_h_quiet_print = Rcpp::as<bool>(housekeeping_list["quiet_print"]);
  parameters.g_h_quiet_test_print = Rcpp::as<bool>(housekeeping_list["quiet_test_print"]);
  
  // age bands for the by age loggers, given in years (kept at their default if not provided)
  if (housekeeping_list.containsElementNamed("age_band_breaks")) {
    std::vector<double> age_band_breaks = Rcpp::as<std::vector<double> >(housekeeping_list["age_band_breaks"]);
    parameters.g_age_band_breaks.clear();
    for (auto &a : age_band_breaks) parameters.g_age_band_breaks.push_back(static_cast<int>(std::round(a * 365)));
  }
  
  // prove that C++ code is being run
  rcpp_out(parameters.g_h_quiet_print, "Rcpp function is working!\n");
  
  // Un pack core parameters
  // -------------------------------------------------
  parameters.g_phi0 = Rcpp::as<double>(core_parameter_list["phi0"]);

  // the rest of the core parameters the individual model uses (kept at their defaults if not
  // provided). Their defaults here and in model_param_list_create() are the same, so default runs
  // are unchanged. Not read: cU, eta, the state durations and mosquito delays, whose defaults differ
  // slightly or that set up other vectors when the parameters are made
  auto read_core = [&core_parameter_list](const char* name, double &value) {
    if (core_parameter_list.containsElementNamed(name)) {
      value = Rcpp::as<double>(core_parameter_list[name]);
    }
  };
  read_core("Q0", parameters.g_Q0);
  read_core("mu0", parameters.g_mu0);
  parameters.g_mean_mosquito_age = 1.0 / parameters.g_mu0;
  read_core("rho", parameters.g_rho);
  read_core("a0", parameters.g_a0);
  if (core_parameter_list.containsElementNamed("sigma2")) {
    double sigma2 = Rcpp::as<double>(core_parameter_list["sigma2"]);
    parameters.g_zeta_meanlog = -sigma2 / 2.0;
    parameters.g_zeta_sdlog = sqrt(sigma2);
  }
  // options to match malariasimulation (off if not provided): fixed biting heterogeneity groups, and
  // one infection draw per bitten person a day
  if (core_parameter_list.containsElementNamed("zeta_groups")) {
    parameters.g_zeta_groups = Rcpp::as<std::vector<double> >(core_parameter_list["zeta_groups"]);
    parameters.g_zeta_group_weights = Rcpp::as<std::vector<double> >(core_parameter_list["zeta_group_weights"]);
  }
  if (core_parameter_list.containsElementNamed("bite_once_a_day")) {
    parameters.g_bite_once_a_day = Rcpp::as<bool>(core_parameter_list["bite_once_a_day"]);
  }
  read_core("b0", parameters.g_b0);
  read_core("b1", parameters.g_b1);
  read_core("dB", parameters.g_dB);
  read_core("IB0", parameters.g_IB0);
  read_core("kB", parameters.g_kB);
  read_core("uB", parameters.g_uB);
  read_core("phi1", parameters.g_phi1);
  read_core("dCA", parameters.g_dCA);
  read_core("IC0", parameters.g_IC0);
  read_core("kC", parameters.g_kC);
  read_core("uCA", parameters.g_uCA);
  read_core("PM", parameters.g_PM);
  read_core("dCM", parameters.g_dCM);
  read_core("d1", parameters.g_d1);
  read_core("dID", parameters.g_dID);
  read_core("ID0", parameters.g_ID0);
  read_core("kD", parameters.g_kD);
  read_core("uD", parameters.g_uD);
  read_core("aD", parameters.g_aD);
  read_core("fD0", parameters.g_fD0);
  read_core("gamma1", parameters.g_gamma1);
  read_core("alphaU", parameters.g_alphaU);
  read_core("cD", parameters.g_cD);
  read_core("cT", parameters.g_cT);

  // severe disease immunity parameters (kept at their defaults if not provided, e.g. older saved inputs)
  if (core_parameter_list.containsElementNamed("theta0")) {
    parameters.g_theta0 = Rcpp::as<double>(core_parameter_list["theta0"]);
    parameters.g_theta1 = Rcpp::as<double>(core_parameter_list["theta1"]);
    parameters.g_dVA = Rcpp::as<double>(core_parameter_list["dVA"]);
    parameters.g_IV0 = Rcpp::as<double>(core_parameter_list["IV0"]);
    parameters.g_kV = Rcpp::as<double>(core_parameter_list["kV"]);
    parameters.g_uVA = Rcpp::as<double>(core_parameter_list["uVA"]);
    parameters.g_fV0 = Rcpp::as<double>(core_parameter_list["fV0"]);
    parameters.g_aV = Rcpp::as<double>(core_parameter_list["aV"]);
    parameters.g_gammaV = Rcpp::as<double>(core_parameter_list["gammaV"]);
    parameters.g_PVM = Rcpp::as<double>(core_parameter_list["PVM"]);
    parameters.g_dVM = Rcpp::as<double>(core_parameter_list["dVM"]);
  }
  
  
  // Un pack barcode parms
  // -------------------------------------------------
  
  parameters.g_num_loci = Rcpp::as<unsigned int>(barcode_list["num_loci"]);
  parameters.g_ibd_length = Rcpp::as<unsigned int>(barcode_list["ibd_length"]);
  parameters.g_barcode_length = static_cast<int>(parameters.g_num_loci * parameters.g_ibd_length);
  parameters.g_plaf = Rcpp::as<std::vector<double> >(barcode_list["plaf"]);
  parameters.g_prob_crossover = Rcpp::as<std::vector<double> >(barcode_list["prob_crossover"]);
  parameters.g_barcode_type = static_cast<Parameters::g_barcode_type_enum>(Rcpp::as<unsigned int>(barcode_list["barcode_type"]));
  parameters.g_mutation_flag = Rcpp::as<bool>(barcode_list["mutation_flag"]);
  parameters.g_mutation_rate = Rcpp::as<std::vector<double> >(barcode_list["mutation_rate"]);
  parameters.g_mutation_treated_modifier = Rcpp::as<double>(barcode_list["mutation_treated_modifier"]);
  
  parameters.g_mutations_today = std::vector<unsigned int>(parameters.g_num_loci,0);
  
  // Un pack drug parameters
  // -------------------------------------------------
  
  // barcode drug related parameters
  parameters.g_resistance_flag = Rcpp::as<bool>(drug_list["resistance_flag"]);
  parameters.g_absolute_fitness_cost_flag = Rcpp::as<bool>(drug_list["absolute_fitness_cost_flag"]);
  parameters.g_number_of_resistance_loci= Rcpp::as<unsigned int>(drug_list["number_of_resistance_loci"]);
  parameters.g_cost_of_resistance = Rcpp::as<std::vector<double> >(drug_list["cost_of_resistance"]);
  parameters.g_resistance_loci = Rcpp::as<std::vector<unsigned int> >(drug_list["resistance_loci"]);
  parameters.g_artemisinin_loci = Rcpp::as<std::vector<unsigned int> >(drug_list["artemisinin_loci"]);
  
  // drug related parameters
  parameters.g_mft_flag = Rcpp::as<bool>(drug_list["mft_flag"]);
  parameters.g_number_of_drugs = Rcpp::as<unsigned int>(drug_list["number_of_drugs"]);
  parameters.g_drug_choice = Rcpp::as<int>(drug_list["drug_choice"]);
  parameters.g_partner_drug_ratios = Rcpp::as<std::vector<double> >(drug_list["partner_drug_ratios"]);
  parameters.g_drugs.reserve(parameters.g_number_of_drugs);
  
  for (unsigned int i = 0; i < parameters.g_number_of_drugs ; i++) {
    
    Rcpp::List drug = Rcpp::as<Rcpp::List>(drug_list["drugs"])[i];
    parameters.g_drugs.emplace_back(
      Rcpp::as<std::vector<double> >(drug["lpf"]),
      Rcpp::as<std::vector<unsigned int> >(drug["barcode_positions"]),
      Rcpp::as<std::vector<unsigned int> >(drug["prophylactic_positions"]),
      Rcpp::as<double>(drug["dur_P"]),                                                    
      Rcpp::as<double>(drug["dur_SPC"]),                                                    
      Rcpp::as<double>(drug["hill_n"]),                                                    
      Rcpp::as<double>(drug["hill_kA"]),                                                    
      Rcpp::as<double>(drug["hill_res_n"]),                                                    
      Rcpp::as<double>(drug["hill_res_kA"])                                                    
    );
    
  }
  
  // vector adaptation parameters
  // -------------------------------------------------
  
  parameters.g_vector_adaptation_flag = Rcpp::as<bool>(vector_adaptation_list["vector_adaptation_flag"]);
  parameters.g_vector_adaptation_loci = Rcpp::as<std::vector<unsigned int> >(vector_adaptation_list["vector_adaptation_loci"]);
  parameters.g_local_oocyst_advantage = Rcpp::as<double>(vector_adaptation_list["local_oocyst_advantage"]);
  parameters.g_gametocyte_sterilisation_flag = Rcpp::as<bool>(vector_adaptation_list["gametocyte_sterilisation_flag"]);
  parameters.g_gametocyte_sterilisation = Rcpp::as<double>(vector_adaptation_list["gametocyte_sterilisation"]);
  parameters.g_oocyst_reduction_by_artemisinin = Rcpp::as<double>(vector_adaptation_list["oocyst_reduction_by_artemisinin"]);
  
  // non malaria fever parameters
  parameters.g_nmf_flag = Rcpp::as<bool>(nmf_list["nmf_flag"]); // are we doing nmf work
  parameters.g_mean_nmf_frequency = Rcpp::as<std::vector<double> >(nmf_list["mean_nmf_frequency"]);
  parameters.g_nmf_age_brackets = Rcpp::as<std::vector<double> >(nmf_list["nmf_age_brackets"]);
  parameters.g_prob_of_testing_nmf = Rcpp::as<double>(nmf_list["prob_of_testing_nmf"]);
  
  // create our temp barcodes here
  Strain::temp_barcode = boost::dynamic_bitset<>(Parameters::g_barcode_length);
  Strain::temp_identity_barcode = boost::dynamic_bitset<>(parameters.g_ibd_length);
  Strain::temp_crossovers = boost::dynamic_bitset<>(parameters.g_num_loci);
  
  // Grab seasonality and spatial
  parameters.g_spatial_type = static_cast<Parameters::g_spatial_type_enum>(Rcpp::as<unsigned int>(spatial_list["spatial_type"]));
  parameters.g_theta = Rcpp::as<vector<double> >(eqSS["theta"]);
  Parameters::g_island_imports_plaf_linked_flag = Rcpp::as<bool>(spatial_list["island_imports_plaf_linked_flag"]); // are we doing dependent draws based on plaf
  
  rcpp_out(parameters.g_h_quiet_print, "Running model of " + enum_spatial_convert(parameters.g_spatial_type) + " spatial type.\n");
  
  // Mosquito steady state values at a population level
  double Sv = Rcpp::as<double>(eqSS["Sv"]);
  double Ev = Rcpp::as<double>(eqSS["Ev"]);
  double Iv = Rcpp::as<double>(eqSS["Iv"]);
  
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  // START: INITIALISATION
  //----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  
  // Add the human population
  std::vector<Person> population;
  population.reserve(parameters.g_N);
  
  // Initialise vectors for keeping biting related variables
  std::vector<double> psi_vector(parameters.g_N);
  std::vector<double> zeta_vector(parameters.g_N);
  std::vector<double> pi_vector(parameters.g_N);
  
  // Add the mosquito population, i.e. scourge
  std::vector<Mosquito> scourge;
  parameters.g_mean_mv = parameters.g_N * (Sv + Ev + Iv);
  scourge.reserve(static_cast<int>(parameters.g_N * (Sv + Ev + Iv) * *std::max_element(parameters.g_theta.begin(), parameters.g_theta.end())));
  parameters.g_scourge_today = parameters.g_mean_mv * parameters.g_theta[parameters.g_calendar_day];
  
  
  rcpp_out(parameters.g_h_quiet_print, "Mean mv = " + std::to_string(parameters.g_mean_mv) + "!\n");
  rcpp_out(parameters.g_h_quiet_print, "Sv = " + std::to_string(Sv) + "!\n");
  rcpp_out(parameters.g_h_quiet_print, "Ev = " + std::to_string(Ev) + "!\n");
  rcpp_out(parameters.g_h_quiet_print, "Iv = " + std::to_string(Iv) + "!\n");
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  // END: INITIALISATION
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  
  Rcpp::NumericMatrix Smat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["Smat"]));
  Rcpp::NumericMatrix Dmat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["Dmat"]));
  Rcpp::NumericMatrix Amat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["Amat"]));
  Rcpp::NumericMatrix Umat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["Umat"]));
  Rcpp::NumericMatrix Tmat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["Tmat"]));
  Rcpp::NumericMatrix Pmat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["Pmat"]));
  Rcpp::NumericMatrix FOImat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["FOI"]));
  Rcpp::NumericMatrix phimat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["phi"]));
  Rcpp::NumericMatrix IBmat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["IBmat"]));
  Rcpp::NumericMatrix ICAmat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["ICAmat"]));
  Rcpp::NumericMatrix ICMmat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["ICMmat"]));
  Rcpp::NumericMatrix IDmat(Rcpp::as<Rcpp::NumericMatrix>(eqSS["IDmat"]));
  vector<double> age_brackets = Rcpp::as<vector<double> >(eqSS["age_brackets"]);
  vector<double> het_brackets = Rcpp::as<vector<double> >(eqSS["het_brackets"]);
  
  // the heterogeneity groups are kept for newborns' maternal immunity. With fixed biting groups each
  // group's zeta lies in its own bracket, so a person's bracket is their group
  parameters.g_het_brackets = het_brackets;
  if (parameters.g_zeta_groups.size() > 0 && parameters.g_zeta_groups.size() != het_brackets.size()) {
    Rcpp::stop("biting_groups must equal the number of het_brackets in the equilibrium");
  }
  parameters.clear_mothers_today();
  std::vector<double>  ICM_Init = Rcpp::as<std::vector<double> >(eqSS["ICM_Init"]);
  
  // severe disease immunity at equilibrium. Older equilibrium states do not have this so start with none
  Rcpp::NumericMatrix IVAmat(ICAmat.nrow(), ICAmat.ncol());
  std::vector<double> IVM_Init(ICM_Init.size(), 0.0);
  if (eqSS.containsElementNamed("IVAmat")) {
    IVAmat = Rcpp::as<Rcpp::NumericMatrix>(eqSS["IVAmat"]);
    IVM_Init = Rcpp::as<std::vector<double> >(eqSS["IVM_Init"]);
  }
  
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  // START: HUMAN INITIALISATION FROM EQUILIBRIUM
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  
  // Use read in R equilibrium state to then allocate each individual accordingly given tehir age and biting heterogeneity
  
  // Initialisation temp variables required
  std::vector<int> infected_human_count;
  infected_human_count.reserve(parameters.g_N);
  int id_counter = 0;
  int num_age_brackets = age_brackets.size();
  int age_bracket_in = 0;
  int het_bracket_in = 0;
  std::vector<double> infection_state_probability(6);
  
  // Temporary strain and pending strain vector needed for initialisation
  std::vector<Strain> temp_strains; temp_strains.reserve(100);
  std::vector<int> temp_infection_time_realisation_vector; temp_infection_time_realisation_vector.reserve(100);         
  std::vector<Person::InfectionStatus> temp_infection_state_realisation_vector; temp_infection_state_realisation_vector.reserve(100); 
  std::vector<boost::dynamic_bitset<> > temp_infection_barcode_realisation_vector; temp_infection_barcode_realisation_vector.reserve(100);   
  
  // starting ibd
  double infection_sum = 0.0;
  for(unsigned int a_i = 0; a_i < age_brackets.size(); a_i++){
    for(unsigned int h_i = 0; h_i < het_brackets.size(); h_i++){
      infection_sum += Dmat(a_i,h_i) + Amat(a_i,h_i) + Tmat(a_i,h_i) + Umat(a_i,h_i); 
    }  
  }
  
  // Draw barcodes as needed
  unsigned int expected_infections = static_cast<unsigned int>(parameters.g_N*infection_sum);
  rcpp_out(parameters.g_h_quiet_print, "expected = " + std::to_string(expected_infections));
  double starting_ibd = Rcpp::as<double>(barcode_list["starting_ibd"]);
  std::vector<boost::dynamic_bitset<> > predrawn_barcodes(expected_infections);
  std::vector<double> ibd_sample_prob(expected_infections, 0.0);
  rcpp_out(parameters.g_h_quiet_print, "Pre - predrawn!\n");
  double ibd_sample_prob_sum = 0.0;
  if(starting_ibd > 0.0001) {
    for(unsigned int ei = 0; ei < expected_infections; ei++){
      predrawn_barcodes[ei] = (Strain::generate_next_barcode());
      if(!ei){
        ibd_sample_prob[ei] = (starting_ibd);
      } else {
        ibd_sample_prob[ei] = ((1-starting_ibd)/expected_infections);
      }
      ibd_sample_prob_sum += ibd_sample_prob[ei];
    }
  }
  rcpp_out(parameters.g_h_quiet_print, "Post - predrawn!\n");
  
  
  // fill population vector
  for (unsigned int n=0; n < parameters.g_N; n++) 
  {
    
    // Set their id
    population.push_back(Person(parameters));
    population[n].set_m_person_ID(id_counter++);
    
    // first find out what age bracket they are in
    // are they in the last - do this first for those people with ages that happen to be above the max age bracket
    if(population[n].get_m_person_age() >= (age_brackets[num_age_brackets-2]))
    {
      age_bracket_in = num_age_brackets-1;
    } 
    if(population[n].get_m_person_age() < age_brackets[0])
    {
      age_bracket_in = 0;
    }
    // if not then loop up to last-1
    for(int age_i = 1 ; age_i < (num_age_brackets-1) ; age_i++)
    {
      if(population[n].get_m_person_age() >= age_brackets[age_i-1] && population[n].get_m_person_age() < age_brackets[age_i])
      {
        age_bracket_in = age_i;
      }
    }
    
    // second find out what heterogeneity bracket they are in
    het_bracket_in = parameters.het_group(population[n].get_m_individual_biting_rate());
    
    infection_state_probability[0] = Smat(age_bracket_in, het_bracket_in);
    infection_state_probability[1] = Dmat(age_bracket_in, het_bracket_in);
    infection_state_probability[2] = Amat(age_bracket_in, het_bracket_in);
    infection_state_probability[3] = Umat(age_bracket_in, het_bracket_in);
    infection_state_probability[4] = Tmat(age_bracket_in, het_bracket_in);
    infection_state_probability[5] = Pmat(age_bracket_in, het_bracket_in);
    
    // Sample their infection state given the probabilities of being in any state given their age and het compartment
    population[n].set_m_infection_state(static_cast<Person::InfectionStatus>(sample1(infection_state_probability, std::accumulate(infection_state_probability.begin(), infection_state_probability.end(),0.0))));
    population[n].set_m_IB(IBmat(age_bracket_in, het_bracket_in));
    population[n].set_m_ICA(ICAmat(age_bracket_in, het_bracket_in));
    population[n].set_m_ID(IDmat(age_bracket_in, het_bracket_in));
    population[n].set_m_ICM_init(ICM_Init[het_bracket_in]);
    if(population[n].get_m_person_age() == 0){
      population[n].set_m_ICM(ICM_Init[het_bracket_in]); 
    }
    else
    {
      population[n].set_m_ICM(ICM_Init[het_bracket_in] * exp(-population[n].get_m_person_age() / parameters.g_dCM));
    }
    population[n].set_m_IVA(IVAmat(age_bracket_in, het_bracket_in));
    population[n].set_m_IVM_init(IVM_Init[het_bracket_in]);
    population[n].set_m_IVM(IVM_Init[het_bracket_in] * exp(-population[n].get_m_person_age() / parameters.g_dVM));
    
    // Schedule change for those who are not susceptible
    if (population[n].get_m_infection_state() != Person::SUSCEPTIBLE)
    {
      population[n].schedule_m_day_of_InfectionStatus_change(parameters);
    }
    
    // Check if mother and if so increase the maternal immunity sum and total number
    if (population[n].get_m_person_age() > 20 * 365 && population[n].get_m_person_age() < 21 * 365)
    {
      parameters.g_sum_maternal_immunity += population[n].get_m_ICA();
      parameters.g_sum_maternal_severe_immunity += population[n].get_m_IVA();
      parameters.g_total_mums++;
    }
    
    // Mothers whose immunity the first day's newborns draw from
    if (Parameters::is_mother_age(population[n].get_m_person_age()))
    {
      parameters.add_mother(population[n].get_m_individual_biting_rate(), population[n].get_m_ICA(), population[n].get_m_IVA());
    }
    
    // If they are infected, i.e. not S or P, then assign their strains and next strain clearance date
    if (population[n].get_m_infection_state() != Person::SUSCEPTIBLE && population[n].get_m_infection_state() != Person::PROPHYLAXIS) 
    {
      // Initialise MOI given their individual biting rate
      population[n].set_m_number_of_strains(static_cast<int>(population[n].get_m_individual_biting_rate()) + 1);
      // The realised infections counter indexes the pending infection vectors, which do not hold these initial strains
      population[n].set_m_number_of_realised_infections(0);
      population[n].schedule_m_day_of_strain_clearance(parameters);
      
      // If they are treated the strains we allocate should have no state change
      if (population[n].get_m_infection_state() == Person::TREATED)
      {
        for (int s = 0; s < population[n].get_m_number_of_strains(); s++)
        {
          
          if(starting_ibd > 0.0001) {
            Strain::temp_barcode = predrawn_barcodes[sample1(ibd_sample_prob, ibd_sample_prob_sum)];
          } else {
            Strain::temp_barcode = Strain::generate_next_barcode();
          }
          
          // draw the likely time if this is the first time at treated.
          // The draw starts at 1 so that the acquisition day is always strictly
          // before the strain's status change day, which is set to 0 below. A
          // draw of 0 would make the two equal and leave the strain with a zero
          // length course, which the rest of the model never produces because
          // every in run state change day is drawn as current_time + 1 or later.
          int temp_t_acquistion = 0 - runiform_int_1(1,static_cast<int>(parameters.g_dur_T) + 1);
          
          // then work out if this is likely not the first time clinically infected
          if (rbernoulli1(parameters.g_ft)) {
            temp_t_acquistion = -13;
          }
          
          temp_strains.push_back( 
            Strain(
              Strain::temp_barcode,
              Strain::m_transition_vector[static_cast<int>(population[n].get_m_infection_state())],
                                         0,
                                         temp_t_acquistion
            )
          );
        }
      }
      // If they are not then they will have state changes assumed equal to the human
      else
      {
        for (int s = 0; s < population[n].get_m_number_of_strains(); s++)
        {
          if(starting_ibd > 0.0001) {
            Strain::temp_barcode = predrawn_barcodes[sample1(ibd_sample_prob, ibd_sample_prob_sum)];
          } else {
            Strain::temp_barcode = Strain::generate_next_barcode();
          }
          
          // somewhat complicated to work out the chance that the strains they have
          // will be producing gametocytes
          
          // first draw the likely time that they would have been acquired
          int temp_acquisition = -population[n].draw_m_day_of_InfectionStatus_change(parameters);
          
          // if they are diseased draw whether this is the first time they are in this state
          // if it is not the first they likely have older strains so just set to -13 
          // This probability relates to the frequency of treatment
          if (population[n].get_m_infection_state() == Person::DISEASED) {
            if (rbernoulli1(parameters.g_ft)) {
              temp_acquisition = -13;
            }
          }
          
          // and assign the strain
          temp_strains.push_back(
            Strain(
              Strain::temp_barcode,
              Strain::m_transition_vector[static_cast<int>(population[n].get_m_infection_state())],
                                         population[n].get_m_day_of_InfectionStatus_change(),
                                         temp_acquisition
            )
          );
        }
      }
      
      
      // Set human strains and associated times of strain state changing and clearing
      population[n].set_m_active_strains(temp_strains); 
      population[n].set_m_day_of_next_strain_state_change();
      infected_human_count.push_back(n);
      
      // clear strains
      temp_strains.clear();
      
    }
    
    std::vector<double> trans_prob = {0.0, 0.0, 0.0};
    
    // Set infection time,state and barcode realisations if they are likely to be harbouring an infection.
    // This is for everyone, as whether the infection starts is decided on the day it starts
    {
      if (rbernoulli1(1.0-exp(-parameters.g_dur_E*FOImat(age_bracket_in, het_bracket_in)))){
        
        // N -> D
        trans_prob[0] = phimat(age_bracket_in, het_bracket_in) * (1 - parameters.g_ft);
        // N -> T
        trans_prob[1] = phimat(age_bracket_in, het_bracket_in) * parameters.g_ft;
        // N -> A
        trans_prob[2] = 1 - phimat(age_bracket_in, het_bracket_in);
        
        // Set outcome probability sum 
        double m_sum_transition_probabilities = trans_prob[0] + trans_prob[1] + trans_prob[2];
        
        // Draw what infection state they move to 
        Person::InfectionStatus m_temp_infection_state = Person::m_transition_vector[sample1(trans_prob, m_sum_transition_probabilities)];
        
        temp_infection_time_realisation_vector.emplace_back(runiform_int_1(parameters.g_current_time, parameters.g_current_time+parameters.g_dur_E));
        temp_infection_state_realisation_vector.emplace_back(m_temp_infection_state);
        temp_infection_barcode_realisation_vector.emplace_back(Strain::generate_next_barcode());
        
        population[n].set_m_infection_time_realisation_vector_from_vector(temp_infection_time_realisation_vector);
        population[n].set_m_infection_state_realisation_vector(temp_infection_state_realisation_vector);
        population[n].set_m_infection_barcode_realisation_vector_from_vector(temp_infection_barcode_realisation_vector);
        
        // clear temps
        temp_infection_time_realisation_vector.clear();
        temp_infection_state_realisation_vector.clear();
        temp_infection_barcode_realisation_vector.clear();
        
      }
    }
    
    // Set the next event day
    population[n].set_m_day_of_next_event();
    
    // Add to the static zeta vector which is required for calculating the overall probability of being bitten, pi
    zeta_vector[n] = population[n].get_m_individual_biting_rate();
  }
  
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  // END: HUMAN INITIALISATION FROM EQUILIBRIUM
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  
  rcpp_out(parameters.g_h_quiet_print, "Human initilisation working\n");
  
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  // START: MOSQUITO INITIALISATION FROM EQUILIBRIUM
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  
  // Mosquito initialisation preallocation
  std::vector<double> mosquito_status_eq{ Sv, Ev, Iv };
  double mosquito_status_eq_sum = mosquito_status_eq[0] + mosquito_status_eq[1] + mosquito_status_eq[2];
  int parent_source = 0;
  std::vector<int> pending_oocyst_time{ 0 };
  std::vector<boost::dynamic_bitset<> > pending_oocyst_barcode_male{ Strain::temp_barcode };
  std::vector<boost::dynamic_bitset<> > pending_oocyst_barcode_female{ Strain::temp_barcode };
  
  // exported barcodes vector set up
  if(parameters.g_spatial_type == Parameters::METAPOPULATION)
  {
    // parameters.g_spatial_export_counter = 0;
    // parameters.g_exported_barcodes.reserve(parameters.g_spatial_exports);
    // parameters.g_spatial_import_counter = 0;
    // parameters.g_imported_barcodes.reserve(parameters.g_spatial_imports);
  }
  
  
  rcpp_out(parameters.g_h_quiet_print, "Mosquito preallocation initilisation working\n");
  rcpp_out(parameters.g_h_quiet_print, std::to_string(scourge.capacity()) + "\n");
  rcpp_out(parameters.g_h_quiet_print, std::to_string(infected_human_count.size()) + "\n");
  
  // mosquito initialisation
  for (unsigned int n = 0; n < scourge.capacity(); n++)
  {
    // Set their id
    scourge.push_back(Mosquito(parameters));
    scourge[n].set_m_mosquito_ID(n);
    
    // Set if on/off season
    if (n >= parameters.g_scourge_today) scourge[n].set_m_mosquito_off_season(true);
    
    // Set infection status
    scourge[n].set_m_mosquito_infection_state(static_cast<Mosquito::InfectionStatus>(sample1(mosquito_status_eq, mosquito_status_eq_sum)));
    
    // Deal with if the mosquito is infected
    // Here we assume they have no pending oocysts but one already burst
    if (scourge[n].get_m_mosquito_infection_state() == Mosquito::INFECTED)
    {
      // Pick a random human for the source of the strain
      parent_source = runiform_int_1(0, infected_human_count.size() - 1);
      
      // If human has only one strain then assign the first strain
      if (population[infected_human_count[parent_source]].get_m_number_of_strains() == 1)
      {
        scourge[n].set_m_oocyst_barcode_male_vector(population[infected_human_count[parent_source]].get_m_person_strain_x(0).get_m_barcode());
        scourge[n].set_m_oocyst_barcode_female_vector(population[infected_human_count[parent_source]].get_m_person_strain_x(0).get_m_barcode());
      }
      // If human has more than one strain then pick random strain for both male and female mosquito barcode
      else
      {
        int temp_choice = runiform_int_1(0, population[infected_human_count[parent_source]].get_m_number_of_strains() - 1);
        scourge[n].set_m_oocyst_barcode_male_vector(population[infected_human_count[parent_source]].get_m_person_strain_x(temp_choice).get_m_barcode());
        scourge[n].set_m_oocyst_barcode_female_vector(population[infected_human_count[parent_source]].get_m_person_strain_x(temp_choice).get_m_barcode());
      }
      
      // exported barcodes vector add barcode
      if(parameters.g_spatial_type == Parameters::METAPOPULATION)
      {
        // if(parameters.g_spatial_export_counter < parameters.g_spatial_exports)
        //   {
        //   parameters.g_exported_barcodes.emplace_back(population[infected_human_count[parent_source]].get_m_person_strain_x(0).get_m_barcode());
        //   parameters.g_spatial_export_counter++;
        // }
      }
      
      // Set the oocyst rupture count to 1
      scourge[n].set_m_ruptured_oocyst_count(1);
      
      // set the time of the rupture (less than today is fine)
      scourge[n].set_m_oocyst_rupture_time_vector({0});
      
      // and set their spzs left to generate
      scourge[n].set_m_oocyst_remaining_spz_count({4});
      scourge[n].m_mosquito_infected = true;
      
    }
    
    // Deal with if the mosquito is exposed
    // Here we will assume there is one pending oocyst with a random realisation time of up to delay.mos days for the purpose of initialisation
    if (scourge[n].get_m_mosquito_infection_state() == Mosquito::EXPOSED)
    {
      // Pick a random human for the source of the strain
      parent_source = runiform_int_1(0, infected_human_count.size() - 1);
      
      int possible_pending = rexpint1(parameters.g_mean_mosquito_age);
      while (possible_pending > parameters.g_delay_mos) {
        possible_pending = rexpint1(parameters.g_mean_mosquito_age);
      }
      
      // If human has only one strain then assign the first strain
      if (population[infected_human_count[parent_source]].get_m_number_of_strains() == 1)
      {
  
        pending_oocyst_time[0] = parameters.g_current_time + parameters.g_delay_mos - possible_pending;
        pending_oocyst_barcode_male[0] = population[infected_human_count[parent_source]].get_m_person_strain_x(0).get_m_barcode();
        pending_oocyst_barcode_female[0] = population[infected_human_count[parent_source]].get_m_person_strain_x(0).get_m_barcode();
        scourge[n].set_m_oocyst_rupture_time_vector(pending_oocyst_time);
        scourge[n].set_m_oocyst_remaining_spz_count({4});
        scourge[n].set_m_oocyst_barcode_male_vector(pending_oocyst_barcode_male);
        scourge[n].set_m_oocyst_barcode_female_vector(pending_oocyst_barcode_female);
        
      }
      // If human has more than one strain then pick random strain for both male and female mosquito barcode
      else
      {
        
        pending_oocyst_time[0] = parameters.g_delay_mos - possible_pending;
        pending_oocyst_barcode_male[0] = population[infected_human_count[parent_source]].get_m_person_strain_x(runiform_int_1(0, population[infected_human_count[parent_source]].get_m_number_of_strains() - 1)).get_m_barcode();
        pending_oocyst_barcode_female[0] = population[infected_human_count[parent_source]].get_m_person_strain_x(runiform_int_1(0, population[infected_human_count[parent_source]].get_m_number_of_strains() - 1)).get_m_barcode();
        scourge[n].set_m_oocyst_rupture_time_vector(pending_oocyst_time);
        scourge[n].set_m_oocyst_remaining_spz_count({4});
        scourge[n].set_m_oocyst_barcode_male_vector(pending_oocyst_barcode_male);
        scourge[n].set_m_oocyst_barcode_female_vector(pending_oocyst_barcode_female);
      }
      
    }
    
    // adjust the mosquito death day based on what infection state they are in
    // switch (scourge[n].get_m_mosquito_infection_state())
    // {
    // case Mosquito::SUSCEPTIBLE:
    //   break;
    // case Mosquito::EXPOSED :
    //   scourge[n].set_m_day_of_death(rexpint1(6.0)+parameters.g_current_time);  
    //   break;
    // case Mosquito::INFECTED:
    //   scourge[n].set_m_day_of_death(rexpint1(5.0)+parameters.g_current_time);  
    //   break;
    // default:
    //   assert(NULL && "Update mosquito death by infection state error - mosquito's infection status not S, E, I");
    // break;
    // }
    
    // schedule mosquito's next day of event
    scourge[n].schedule_m_day_of_next_event();
    
  }
  
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  // END: MOSQUITO INITIALISATION FROM EQUILIBRIUM
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  
  rcpp_out(parameters.g_h_quiet_print, "Mosquito initilisation working\n");
  
  
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  // BEGIN: LOGGING AND RETURN
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  
  
  // convert exproted barcodes to vector of vector of bool
  std::vector<SEXP>  Exported_Barcodes_Booleans(parameters.g_spatial_total_exported_barcodes);
  std::vector<SEXP>  Exported_Oocysts_Booleans(parameters.g_spatial_total_exported_oocysts);
  if(parameters.g_spatial_type == Parameters::METAPOPULATION)
  {
    
    // export barocdes
    for(unsigned int temp_status_iterator = 0; temp_status_iterator < parameters.g_spatial_total_exported_barcodes ; temp_status_iterator++)
    {
      Exported_Barcodes_Booleans[temp_status_iterator] = bitset_to_sexp(parameters.g_spatial_exported_barcodes[temp_status_iterator], parameters.g_barcode_length);
    }
    
    // export oocysts
    for(unsigned int temp_status_iterator = 0; temp_status_iterator < parameters.g_spatial_total_exported_oocysts ; temp_status_iterator++)
    {
      Exported_Oocysts_Booleans[temp_status_iterator] = bitset_to_sexp(parameters.g_spatial_exported_oocysts[temp_status_iterator], parameters.g_barcode_length);
    }
    
  }
  
  
  
  // Final infection states
  std::vector<int> Infection_States(parameters.g_N);
  std::vector<double> Ages(parameters.g_N);
  std::vector<double> IB(parameters.g_N);
  std::vector<double> ICA(parameters.g_N);
  std::vector<double> ICM(parameters.g_N);
  std::vector<double> ID(parameters.g_N);
  std::vector<double> IVA(parameters.g_N);
  std::vector<double> IVM(parameters.g_N);
  
  // status eq for logging and other logging variables 
  std::vector<double> status_eq = { 0,0,0,0,0,0 };
  
  // loop through population and grab ages and immunities for error checking
  for (unsigned int element = 0; element < parameters.g_N ; element++) 
  {
    
    // Match infection state and schedule associated next state change
    switch (population[element].get_m_infection_state())
    {
    case Person::SUSCEPTIBLE:
      status_eq[0]++;
      break;
    case Person::DISEASED:
      status_eq[1]++;
      break;
    case Person::ASYMPTOMATIC:
      status_eq[2]++;
      break;
    case Person::SUBPATENT:
      status_eq[3]++;
      break;
    case Person::TREATED:
      status_eq[4]++;
      break;
    case Person::PROPHYLAXIS:
      status_eq[5]++;
      break;
    default:
      assert(NULL && "Schedule Infection Status Change Error - person's infection status not S, D, A, U, T or P");
    break;
    }
    
    // Ages and immunity 
    // TODO: Figure out the best way of standardising this logging 
    // Something like passing in a function name within the param_list which is the 
    // name for a logger written else where which then returns the Loggers obeject below
    Infection_States[element] = static_cast<int>(population[element].get_m_infection_state());
    population[element].update_immunities_to_today(parameters);
    Ages[element] = population[element].get_m_person_age();
    IB[element] = population[element].get_m_IB();
    ICA[element] = population[element].get_m_ICA();
    ICM[element] = population[element].get_m_ICM();
    ID[element] = population[element].get_m_ID();
    IVA[element] = population[element].get_m_IVA();
    IVM[element] = population[element].get_m_IVM();
    
  }
  
  // divide by population size and log counter and print to give overview
  rcpp_out(parameters.g_h_quiet_print, "S | D | A | U | T | P:\n");
  
  for (int element = 0; element < 6; element++) 
  {
    status_eq[element] /= (parameters.g_N);
    rcpp_out(parameters.g_h_quiet_print, std::to_string(status_eq[element]) + " | ");
  }
  
  // Create Rcpp loggers list
  Rcpp::List Loggers = Rcpp::List::create(Rcpp::Named("S")=status_eq[0],Rcpp::Named("D")=status_eq[1],Rcpp::Named("A")=status_eq[2],
                                          Rcpp::Named("U")=status_eq[3],Rcpp::Named("T")=status_eq[4],Rcpp::Named("P")=status_eq[5],
                                                                                                                                Rcpp::Named("InfectionStates")=Infection_States, Rcpp::Named("Ages")=Ages, 
                                                                                                                                Rcpp::Named("IB")=IB,Rcpp::Named("ICA")=ICA,Rcpp::Named("ICM")=ICM,Rcpp::Named("ID")=ID);
  
  // Severe disease immunity appended so earlier positions are unchanged
  Loggers.push_back(IVA, "IVA");
  Loggers.push_back(IVM, "IVM");
  
  
  // Create universe ptr for memory-continuiation
  Rcpp::XPtr<Universe> universe_ptr(new Universe{ population, psi_vector, zeta_vector, pi_vector, scourge, parameters},
                                    true);
  
  // Return Named List with pointer and loggers
  // If spatial also required then export the barcodes
  if(parameters.g_spatial_type == Parameters::METAPOPULATION)
  {
    return Rcpp::List::create(Rcpp::Named("Ptr") = universe_ptr, Rcpp::Named("Loggers")=Loggers, 
                              Rcpp::Named("Exported_Barcodes")=Exported_Barcodes_Booleans,
                              Rcpp::Named("Exported_Oocysts")=Exported_Oocysts_Booleans);
  } 
  else
  {
    return Rcpp::List::create(Rcpp::Named("Ptr") = universe_ptr, Rcpp::Named("Loggers")=Loggers);
  }
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  // fini
  // ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
  
}


