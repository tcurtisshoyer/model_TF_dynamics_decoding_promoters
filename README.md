# model_TF_dynamics_decoding_promoters
Code for the mathematical model in "Computational screen of promoter configurations that robustly sense transcription factor dynamics"

Model formulation, implementation, simulation, and analysis methodology: Please refer to the Methods section of "Computational screen of promoter configurations that robustly sense transcription factor dynamics" for detailed information on the model formulation, implementation, simulation, and analysis methodology

Use "Main_Publication.py" to perform the computational screen on a set of specified promoter configurations with an input parameter space.

Functions that define the ODE model and the TF dynamics input are imported from "Functions_ODEmodels.py" and "Functions_SquareWaves".

--- INPUTS:

"Main_Publication.py" takes parameter spaces from the "ParamSpaces" directory. Parameter spaces for a set of example configurations are provided in files (one row per parameter set) named as "ParamSpace_Full_LHS_topoID_#####.csv" where ##### is a unique ID ("topoID") specifying a configuration that is defined in different file (one row per configuration) that holds all the configurations, e.g. "ParamSpace_Topo_Classified_pd_Subset_2_3_4_State_Natural_LessThan3RegTransitions.csv" for the configurations in screen 1 of the paper and "ParamSpace_Topo_Classified_pd_Subset_2or3State_NoRepressorTranscr.csv" for the configurations in screen 2 of the paper. The user can also generate parameter spaces for a set of configurations using "MakeParamSpace_LatinHyperSpaceSampling_AllModels_SaturatingTF_byTopo.py" in the "ParamSpaces" directory, either by first generating their own Latin Hypercube Sample (LHS sample) or using the pre-generated LHS sample located in "LatinHyperCubeSamples_28param_1000samples_v02_29JUL2025.xlsx".

--- OUTPUTS:

"Main_Publication.py" saves out the following results to a "Results" directory:
- For each configuration, a data table (one row per parameter set) with the model inputs and outputs for each parameter set. Example: "data_oneRowPerParamSet_topoID_30073.csv"
- For the entire screen, a summary data table (one row per configuration) with the robustness and parameter preference calculations for each configuration. Example: "data_oneRowPerConfig.xlsx". Note that parameter preferences for all parameters except n_TF are given as log10(Parameter). 
- (if Toggle_PlotTimecourses=True) Timecourse plots of [TF], Promoter States (I/P/A/R), and mRNA for sustained (left) versus (pulsatile) TF inputs. Example: "Timecourse_Dynamics_topo_30073_paramID_1"

--- Notes on Terminology and Definitions in the Code (compared to the paper):

1) The transition rate constant is defined in the code as: kij = kij_0 * (rho_B*epsilon_ij_B  + (1-rho_B)*epsilon_ij_U). 
With this definition, epsilon_ij_B=1 corresponds to TF-independent, epsilon_ij_B>1 corresponds to positive regulation by the TF, and 0<epsilon_ij_B<1 corresponds to negative regulation by the TF.
Also, with this definition, epsilon_ij_U=1 for all cases.

2) "Topology" (abbrev. "Topo") is used interchangeably with "Promoter Configuration", which is the term used in the paper.

3) The configuration families ("topoFamily") in the code are labeled 10000/20000/30000/4000000 and correspond to "2 State IA"/"3 State IAR"/"3 State IPA"/"4 State IPAR" model families in the paper. (Note that in the code the number-based labeling is used to connect directly to the Unique ID labels of each configuration, "topoID")

4) In the configuration classification in configuration set files (e.g. "ParamSpace_Topo_Classified_pd_Subset_2_3_4_State_Natural_LessThan3RegTransitions.csv" for the configurations in screen 1), the field "Class_Natural" with options "Natural"/"NonNatural" corresponds to "Simple"/"Bifunctional" classification in the paper. There are additionally other classification categories that appear in the configuration sets () that are not used the paper.
