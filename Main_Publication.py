# -*- coding: utf-8 -*-
"""
Created on Fri May  2 13:10:08 2025

@author: tcsho
"""
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import sys
from timeit import default_timer as timer

# Packages for ODEs
from scipy.integrate import solve_ivp

# Import ODE Model Functions
from Functions_ODEmodels import ODE_Model_4State_ConstantInput

# Import Square Wave Input Functions
from Functions_SquareWaves import func_SquareWave
from Functions_SquareWaves import getEvents_SquareWave02

#%% Documentation

# Code for the mathematical model in "Computational screen of promoter configurations that robustly sense transcription factor dynamics"

# Model formulation, implementation, simulation, and analysis methodology: Please refer to the Methods section of "Computational screen of promoter configurations that robustly sense transcription factor dynamics" for detailed information on the model formulation, implementation, simulation, and analysis methodology

# Use "Main_Publication.py" to perform the computational screen on a set of specified promoter configurations with an input parameter space.

# Functions that define the ODE model and the TF dynamics input are imported from "Functions_ODEmodels.py" and "Functions_SquareWaves".

# INPUTS:
# "Main_Publication.py" takes parameter spaces from the "ParamSpaces" directory. Parameter spaces for a set of example configurations are provided in files (one row per parameter set) named as "ParamSpace_Full_LHS_topoID_#####.csv" where ##### is a unique ID ("topoID") specifying a configuration that is defined in different file (one row per configuration) that holds all the configurations, e.g. "ParamSpace_Topo_Classified_pd_Subset_2_3_4_State_Natural_LessThan3RegTransitions.csv" for the configurations in screen 1 of the paper and "ParamSpace_Topo_Classified_pd_Subset_2or3State_NoRepressorTranscr.csv" for the configurations in screen 2 of the paper. The user can also generate parameter spaces for a set of configurations using "MakeParamSpace_LatinHyperSpaceSampling_AllModels_SaturatingTF_byTopo.py" in the "ParamSpaces" directory, either by first generating their own Latin Hypercube Sample (LHS sample) or using the pre-generated LHS sample located in "LatinHyperCubeSamples_28param_1000samples_v02_29JUL2025.xlsx".

# OUTPUTS:
# "Main_Publication.py" saves out the following results to a "Results" directory:
# - For each configuration, a data table (one row per parameter set) with the model inputs and outputs for each parameter set. Example: "data_oneRowPerParamSet_topoID_30073.csv"
# - For the entire screen, a summary data table (one row per configuration) with the robustness and parameter preference calculations for each configuration. Example: "data_oneRowPerConfig.xlsx". Note that parameter preferences for all parameters except n_TF are given as log10(Parameter). 
# - (if Toggle_PlotTimecourses=True) Timecourse plots of [TF], Promoter States (I/P/A/R), and mRNA for sustained (left) versus (pulsatile) TF inputs. Example: "Timecourse_Dynamics_topo_30073_paramID_1"


# Notes on Terminology and Definitions in the Code (compared to the paper):

# 1) The transition rate constant is defined in the code as: kij = kij_0 * (rho_B*epsilon_ij_B  + (1-rho_B)*epsilon_ij_U). 
# With this definition, epsilon_ij_B=1 corresponds to TF-independent, epsilon_ij_B>1 corresponds to positive regulation by the TF, and 0<epsilon_ij_B<1 corresponds to negative regulation by the TF.
# Also, with this definition, epsilon_ij_U=1 for all cases.

# 2) "Topology" (abbrev. "Topo") is used interchangeably with "Promoter Configuration", which is the term used in the paper.

# 3) The configuration families ("topoFamily") in the code are labeled 10000/20000/30000/4000000 and correspond to "2 State IA"/"3 State IAR"/"3 State IPA"/"4 State IPAR" model families in the paper. (Note that in the code the number-based labeling is used to connect directly to the Unique ID labels of each configuration, "topoID")

# 4) In the configuration classification in configuration set files (e.g. "ParamSpace_Topo_Classified_pd_Subset_2_3_4_State_Natural_LessThan3RegTransitions.csv" for the configurations in screen 1), the field "Class_Natural" with options "Natural"/"NonNatural" corresponds to "Simple"/"Bifunctional" classification in the paper. There are additionally other classification categories that appear in the configuration sets () that are not used the paper.

#%% Topology Space
# Promoter Configuration Nomenclature
# States I/A/R/P are numbered States 0/1/2/3
# Si = {0,1} specify the presence/absence (1/0) of State i. 
# Tij = {0,1,2,3} specify the type of transition from State i --> State j, with {0,1,2,3} = {'Absent', 'TF_Independent', 'TF_Positive_Regulation', 'TF_Negative_Regulation'}
# TranscriptionModel = {0,1,2} specifies the transcription rate model, with {0,1,2} = {'TF_Independent', 'TF_Activated', 'TF_Repressed'}

TopoSpace = pd.read_csv(os.path.join('ParamSpaces','ParamSpace_Topo_Classified_pd_Subset_2_3_4_State_Natural_LessThan3RegTransitions.csv'), index_col=0) 

# Select a subset of topologies to analyze
topoIDs_subset = [4017498,30073, # Pulse Filtering, Screen 1
                      20539,4010964, # Pulse Boosting, Screen 1
                      20386, # Dual Function, Screen 1
                      10001,10002, # Controls
                      ]

TopoSpace = TopoSpace[TopoSpace["topoID"].isin(topoIDs_subset)]

#%% Param Spaces (Pre-Generated and Split by Topology)
# See ODE model function for parameter utilization.
# kij_0: TF-unbound transition rate constant for State i --> State j transition. By convention, kij_0=0 for Absent, otherwise kij_0>0.
# epsilon_ij_B: TF-bound rate coefficient ("regulation strength") for State i --> State j transition. By convention, epsilon_ij_B=1 for Absent/TF_Independent, epsilon_ij_B>1 for TF_Positive_Regulation, and 0<epsilon_ij_B<1 for TF_Negative_Regulation.
# epsilon_ij_U: TF-unbound rate coefficient for State i --> State j transition. By convention, epsilon_ij_U=1 for all valid transitions.
# k_transcrip_max: maximum regulated transcription rate constant
# d_mRNA: mRNA decay rate constant
# Kd_TF: Kd for TF binding to DNA
# n_TF: Hill coefficient for TF binding to DNA
# TF: TF concentration when TF input is ON ("TF1" state)
# k_transcrip_0: unregulated/basal transcription rate constant

paramSpace_Directory = 'ParamSpaces'
paramSpace_BaseFilename = 'ParamSpace_Full_LHS' # LHS Sweep: 'ParamSpace_Full_LHS' / Gridded Sweep: 'ParamSpace_Full_SingleParamSweep'

#%% Output Directory
outDir = 'Results_ExampleOutputs'
if not os.path.exists(outDir):
    os.makedirs(outDir) 

#%% Analysis Settings

# Base Dynamics Pulsatile
Num_Pulses_Pulsatile = 10
Width_Pulse_On_Pulsatile = 1
Width_Pulse_Off_Pulsatile = 1
Width_PreStimulationRest_Pulsatile = 1
Amplitude_On_Pulsatile = 1 # Note: [TF]_ON = Amplitude_On_Pulsatile*TF = TF
Amplitude_Off_Pulsatile = 0 # Note: [TF]_OFF = Amplitude_Off_Pulsatile*TF = 0

# Base Dynamics Sustained with matched AUC, Amplitude, and Stimulation End Time
Num_Pulses_Sustained = 1
Width_Pulse_On_Sustained = 10
Width_Pulse_Off_Sustained = 0
Width_PreStimulationRest_Sustained = 10
Amplitude_On_Sustained = 1 # Note: [TF]_ON = Amplitude_On_Sustained*TF = TF
Amplitude_Off_Sustained = 0 # Note: [TF]_OFF = Amplitude_Off_Sustained*TF = 0

# Configuration Level Analyses
Cutoffs_Activator_Repressor = [1/2,2] # Apply to the FoldChange_mRNA_ContTF1_vs_ContTF0 = mRNA_ss_Continuous_TF1/mRNA_ss_Continuous_TF0
Cutoffs_PulseBoosting_PulseFiltering = [1/2,2] # Apply to the PSR = mRNA_AUC_Pulsatile / mRNA_AUC_Sustained
Toggle_ComputeParameterPreferences = True # Compute parameter preferences for Pulse Filtering and Pulse Boosting Groups

# ODE Solver Settings
# See where scipy.integrate.solve_ivp is called in the code and refer to the scipy.integrate.solve_ivp documentation
method_ODEsolver = 'LSODA'
atol_ODEsolver = 1E-10
rtol_ODEsolver = 1E-3
dt = .01 # This sets the time interval for storing solutions (t_eval in solve_ivp), NOT for solving the ODE (because LSODA is an adaptaptive time-step method)
Width_PostStimulationRest = 60 # 60 is approx. 2 x max time for mRNA to decay to 5%, i.e. 2*np.log(.05)/d_mRNA_min for d_mRNA_min=0.1

# Plotting Settings
Toggle_PlotTimecourses = True
plt.rcParams.update({'font.size': 6,'font.family': 'sans-serif','font.sans-serif': ['Calibri']})

# Toggles
Toggle_ClipTimeWindow = False # Clip the plotting of timecourses to 10 time units after end of dynamic inputs

#%% Data Structures
data_oneRowPerParamSet = []
headers_data_oneRowPerParamSet = [
    # Inputs
    'topoID','topoFamily','paramID',
    'S0','S1','S2','S3',
    'T01','T02','T03','T10','T12','T13','T20','T21','T23','T30','T31','T32',
    'TranscriptionModel',
    'k01_0','k02_0','k03_0','k10_0','k12_0','k13_0','k20_0','k21_0','k23_0','k30_0','k31_0','k32_0',
    'epsilon_01_B','epsilon_02_B','epsilon_03_B','epsilon_10_B','epsilon_12_B','epsilon_13_B',
    'epsilon_20_B','epsilon_21_B','epsilon_23_B','epsilon_30_B','epsilon_31_B','epsilon_32_B',
    'epsilon_01_U','epsilon_02_U','epsilon_03_U','epsilon_10_U','epsilon_12_U','epsilon_13_U',
    'epsilon_20_U','epsilon_21_U','epsilon_23_U','epsilon_30_U','epsilon_31_U','epsilon_32_U',
    'k_transcrip_0','k_transcrip_max','d_mRNA','Kd_TF','n_TF','TF',
    # Outputs
    'mRNA_ss_Continuous_TF0','mRNA_ss_Continuous_TF1','FoldChange_mRNA_ContTF1_vs_ContTF0',
    'mRNA_AUC_basalSubtracted_Pulsatile','mRNA_AUC_basalSubtracted_Sustained','PSR',
    'mRNA_AUC_Pulsatile_raw','mRNA_AUC_Sustained_raw'
    ]

data_oneRowPerConfig = []
headers_data_oneRowPerConfig = ['topoID',
     'num_ParamSets',
    'Fraction_Activator',
    'Fraction_Repressor',
    'Fraction_NoResponse',
    'Fraction_PulseFiltering_And_Activator', 
    'Fraction_PulseBoosing_And_Activator']

Flag_autogenerateHeaders = True # Note: If Toggle_ComputeParameterPreferences==True, headers updated automatically to include these too

#%% Parameter Sweep

# Loop thru topologies
for topoID in np.unique(TopoSpace['topoID']):
   
    start_TopoTimer = timer()
    
    # Load Param Space
    ParamSpace_thisTopo = pd.read_csv(os.path.join(paramSpace_Directory,paramSpace_BaseFilename + '_topoID_' + str(topoID) + '.csv'), index_col=0)
    
    # Loop thru parameter sets
    data_oneRowPerParamSet_thisTopo = []
    for paramSet in ParamSpace_thisTopo.itertuples(index=False):
        
        # Unpack Params
        topoID = paramSet.topoID
        paramID = paramSet.paramID
        kij_0 = np.array([[0,paramSet.k01_0,paramSet.k02_0,paramSet.k03_0],
                          [paramSet.k10_0,0,paramSet.k12_0,paramSet.k13_0],
                          [paramSet.k20_0,paramSet.k21_0,0,paramSet.k23_0],
                          [paramSet.k30_0,paramSet.k31_0,paramSet.k32_0,0]])
        epsilon_ij_U = np.array([[0,paramSet.epsilon_01_U,paramSet.epsilon_02_U,paramSet.epsilon_03_U],
                                 [paramSet.epsilon_10_U,0,paramSet.epsilon_12_U,paramSet.epsilon_13_U],
                                 [paramSet.epsilon_20_U,paramSet.epsilon_21_U,0,paramSet.epsilon_23_U],
                                 [paramSet.epsilon_30_U,paramSet.epsilon_31_U,paramSet.epsilon_32_U,0]])
        epsilon_ij_B = np.array([[0,paramSet.epsilon_01_B,paramSet.epsilon_02_B,paramSet.epsilon_03_B],
                                 [paramSet.epsilon_10_B,0,paramSet.epsilon_12_B,paramSet.epsilon_13_B],
                                 [paramSet.epsilon_20_B,paramSet.epsilon_21_B,0,paramSet.epsilon_23_B],
                                 [paramSet.epsilon_30_B,paramSet.epsilon_31_B,paramSet.epsilon_32_B,0]])
        TranscriptionModel = paramSet.TranscriptionModel
        k_transcrip_0 = paramSet.k_transcrip_0
        k_transcrip_max = paramSet.k_transcrip_max
        d_mRNA = paramSet.d_mRNA
        Kd_TF = paramSet.Kd_TF
        n_TF = paramSet.n_TF
        TF = paramSet.TF
        
        # ------------------------------------------------
        # Analysis of Response to Continuous Absence ("TF0") or Presence ("TF1") of TF
        #   Compute: 'mRNA_ss_Continuous_TF0','mRNA_ss_Continuous_TF1','FoldChange_mRNA_ContTF1_vs_ContTF0'
        # ------------------------------------------------
        
        # [1] Determine Steady State for Continuous TF=0 and store as y0_TF0
        tend_ss = 1E8
        t_span_ss = [0,tend_ss]
        ft_ss0 = 0
        y0_ss0 = [1,0,0,0,0] # [P0_0,P1_0,P2_0,P3_0,mRNA_0]
        
        # Numerical Solution
        result = solve_ivp(ODE_Model_4State_ConstantInput, t_span_ss, y0_ss0, 
                            method = method_ODEsolver,
                            atol = atol_ODEsolver, rtol = rtol_ODEsolver,
                            args = (kij_0,epsilon_ij_U,epsilon_ij_B,Kd_TF,n_TF,TranscriptionModel,k_transcrip_0,k_transcrip_max,d_mRNA,TF,ft_ss0)) 
    
        # Output Timecourses
        t = result.t
        y = result.y
        P0 = y[0,:]
        P1 = y[1,:]
        P2 = y[2,:]
        P3 = y[3,:]
        mRNA = y[4,:]
        
        # Set y0 for future use
        y0_TF0 = [P0[-1],P1[-1],P2[-1],P3[-1],mRNA[-1]]
        
        # Record steady state mRNA
        mRNA_ss_Continuous_TF0 = mRNA[-1]
        
        
        # [2] Determine Steady State for Continuous TF=1 and store as y0_TF1
        tend_ss = 1E8
        t_span_ss = [0,tend_ss]
        ft_ss1 = 1
        y0_ss1 = y0_TF0
        
        # Numerical Solution
        result = solve_ivp(ODE_Model_4State_ConstantInput, t_span_ss, y0_ss1, 
                            method = method_ODEsolver,
                            atol = atol_ODEsolver, rtol = rtol_ODEsolver,
                            args = (kij_0,epsilon_ij_U,epsilon_ij_B,Kd_TF,n_TF,TranscriptionModel,k_transcrip_0,k_transcrip_max,d_mRNA,TF,ft_ss1)) 
    
        # Output Timecourses
        t = result.t
        y = result.y
        P0 = y[0,:]
        P1 = y[1,:]
        P2 = y[2,:]
        P3 = y[3,:]
        mRNA = y[4,:]
        
        # Set y0 for future use
        y0_TF1 = [P0[-1],P1[-1],P2[-1],P3[-1],mRNA[-1]]
        
        # Record steady state mRNA
        mRNA_ss_Continuous_TF1 = mRNA[-1]
        
        # [3] Compute Fold Change (F) for mRNA_ss in Continuous Presence vs Absence of TF
        # Defintiion of Fold Change of B vs A:
            # F(B,A) = B/A, A!=0
            # F(B,0) = sign(B) * 1E10 (i.e. an Arbitrary High Number of Same Sign as B)
        if not mRNA_ss_Continuous_TF0==0:
            FoldChange_mRNA_ContTF1_vs_ContTF0 = mRNA_ss_Continuous_TF1/mRNA_ss_Continuous_TF0
        else:
            FoldChange_mRNA_ContTF1_vs_ContTF0 = np.sign(mRNA_ss_Continuous_TF1)*1E10
        
        
        
        # ------------------------------------------------
        # Analysis of Response to Pulsatile and Sustained Dynamics
        #   Compute: 'mRNA_AUC_Pulsatile','mRNA_AUC_Sustained','PSR'
        # ------------------------------------------------
       
        # Loop thru TF Dynamics Input Types
        for StimulationType in ['Pulsatile','Sustained']:
            
            # Get Initial Condition
            y0 = y0_TF0
            
            # Get Dynamics Parameters
            if StimulationType=='Pulsatile':
                Num_Pulses = Num_Pulses_Pulsatile
                Width_Pulse_On = Width_Pulse_On_Pulsatile
                Width_Pulse_Off = Width_Pulse_Off_Pulsatile
                Width_PreStimulationRest = Width_PreStimulationRest_Pulsatile
                Amplitude_On = Amplitude_On_Pulsatile
                Amplitude_Off = Amplitude_Off_Pulsatile
            elif StimulationType=='Sustained':
                Num_Pulses = Num_Pulses_Sustained
                Width_Pulse_On = Width_Pulse_On_Sustained
                Width_Pulse_Off = Width_Pulse_Off_Sustained
                Width_PreStimulationRest = Width_PreStimulationRest_Sustained
                Amplitude_On = Amplitude_On_Sustained
                Amplitude_Off = Amplitude_Off_Sustained

            # Numerical Solution (Piecewise)
            # Create Dynamic Input
            Event_Start, Event_End, Event_Values, t_StartStimulation, t_EndStimulation, __, __, __ = getEvents_SquareWave02(Width_PostStimulationRest,Num_Pulses,Width_Pulse_On,Width_Pulse_Off,Width_PreStimulationRest,Amplitude_On,Amplitude_Off)
            # Solve
            for id_event, t_event_start in enumerate(Event_Start):
                t_event_end = Event_End[id_event]
                ft = Event_Values[id_event]
                
                t_span_segment = [t_event_start,t_event_end]
                nTimePoints_segment = int((np.diff(t_span_segment)[0])/dt + 1)
                t_eval_segment = np.linspace(t_event_start, t_event_end, nTimePoints_segment)
                if id_event==0:
                    y0_segment = y0
                else:
                    y0_segment = y[:,-1]
    
                result = solve_ivp(ODE_Model_4State_ConstantInput, t_span_segment, y0_segment,  
                                    method = method_ODEsolver,
                                    t_eval = t_eval_segment,
                                    atol = atol_ODEsolver, rtol = rtol_ODEsolver,
                                    args = (kij_0,epsilon_ij_U,epsilon_ij_B,Kd_TF,n_TF,TranscriptionModel,k_transcrip_0,k_transcrip_max,d_mRNA,TF,ft)) 
                
                if id_event==0:
                    t = result.t
                    y = result.y
                else:
                    t = np.hstack((t,result.t[1:])) # Remove first timepoint b/c equal to tend from previous segment
                    y = np.hstack((y,result.y[:,1:])) # Remove first timepoint b/c equal to yend from previous segment

            # Output Timecourses
            P0 = y[0,:]
            P1 = y[1,:]
            P2 = y[2,:]
            P3 = y[3,:]
            mRNA = y[4,:]
            
            # Compute mRNA_AUC_basalSubtracted (assumes start at TF=0)
            t_start_integration = 1 # Earliest stimulation start time
            mRNA_AUC = np.trapezoid( mRNA[t >= t_start_integration], t[t >= t_start_integration] )
            mRNA_AUC_basalSubtracted = np.trapezoid( mRNA[t >= t_start_integration] - mRNA[0], t[t >= t_start_integration] )
            # Assign
            if StimulationType=='Pulsatile':
                mRNA_AUC_Pulsatile = mRNA_AUC
                mRNA_AUC_basalSubtracted_Pulsatile = mRNA_AUC_basalSubtracted
            elif StimulationType=='Sustained':
                mRNA_AUC_Sustained = mRNA_AUC
                mRNA_AUC_basalSubtracted_Sustained = mRNA_AUC_basalSubtracted

            # [Optional] Plot Timecourse
            if Toggle_PlotTimecourses:
                
                # Set up Timecourse Plot (on first dynamics input only)
                if StimulationType=='Pulsatile':
                    fig,ax = plt.subplots(nrows=6,ncols=2,sharex='all',sharey='row',figsize=(6.4, 6.4),gridspec_kw={'height_ratios': [2, 1, 1, 1, 1, 2]})
                    
                # Assign Column of Plot (Sustained at Left, Pulsatile at Right)
                if StimulationType=='Pulsatile':
                   col = 1
                elif StimulationType=='Sustained':
                    col = 0
                
                # Input [TF] = f(t)
                func_SquareWave_vec = np.vectorize(func_SquareWave)
                ft = func_SquareWave_vec(t,Num_Pulses,Width_Pulse_On,Width_Pulse_Off,Width_PreStimulationRest,Amplitude_On,Amplitude_Off)
                TF_act_timecourse = ft*TF
                if Amplitude_On<1E5: # Very small numbers not handeled well by func_SquareWave_vec
                    ft = (Amplitude_On) * func_SquareWave_vec(t,Num_Pulses,Width_Pulse_On,Width_Pulse_Off,Width_PreStimulationRest,1,Amplitude_Off)
                    TF_act_timecourse = ft*TF
                
                ax[0,col].plot(t,TF_act_timecourse, linewidth=1, color='k')
                ax[0,col].fill_between(t, 0, TF_act_timecourse, alpha=0.3, color='k') # Shade TF Dynamics
                
                # Promoter State
                ax[1,col].plot(t,P0,label='I', color='k', linewidth=1)
                ax[2,col].plot(t,P3,label='P', color='k', linewidth=1)
                ax[3,col].plot(t,P1,label='A', color='k', linewidth=1)
                ax[4,col].plot(t,P2,label='R', color='k', linewidth=1)
                
                # mRNA
                ax[5,col].plot(t,mRNA, linewidth=1, color='k')
                ax[5,col].fill_between(t[t >= t_start_integration], mRNA[0], mRNA[t >= t_start_integration], alpha=0.3, color='k') # Shade AUC_basalSubtracted
        
        # Compute Pulsatile-to-Sustained Ratio (PSR) = mRNA_AUC_Pulsatile / mRNA_AUC_Sustained
        # Implementation Note:
            # Check if AUC is not signficantly different from the basal reference AUC
            # If NOT significantly different, set AUC to min detectable percent difference with sign based on steady state response
            # Note: This is done to avoid artifacts from very small AUC due to numerical solution tolerances
        tol_percent_AUC = 1E-3 # Tolerance given as percent difference compared to AUC_TF0_ref
        mRNA_AUC_TF0_ref = np.trapezoid(mRNA[0] * np.ones(t[t >= t_start_integration].shape), t[t >= t_start_integration] ) # Reference is same for both Pulsatie and Sustained
        if abs(mRNA_AUC_basalSubtracted_Pulsatile/mRNA_AUC_TF0_ref)<tol_percent_AUC:
            if not (FoldChange_mRNA_ContTF1_vs_ContTF0<Cutoffs_Activator_Repressor[0]): # Activator or Non-Responsive
                mRNA_AUC_basalSubtracted_Pulsatile = tol_percent_AUC * mRNA_AUC_TF0_ref * (1)
            else: # Repressor
                mRNA_AUC_basalSubtracted_Pulsatile = tol_percent_AUC * mRNA_AUC_TF0_ref * (-1)
        if abs(mRNA_AUC_basalSubtracted_Sustained/mRNA_AUC_TF0_ref)<tol_percent_AUC:
            if not (FoldChange_mRNA_ContTF1_vs_ContTF0<Cutoffs_Activator_Repressor[0]): # Activator or Non-Responsive
                mRNA_AUC_basalSubtracted_Sustained = tol_percent_AUC * mRNA_AUC_TF0_ref * (1)
            else: # Repressor
                mRNA_AUC_basalSubtracted_Sustained = tol_percent_AUC * mRNA_AUC_TF0_ref * (-1)        
        # Compute Pulsatile-to-Sustained Ratio (PSR)
        PSR = mRNA_AUC_basalSubtracted_Pulsatile / mRNA_AUC_basalSubtracted_Sustained

        # Log Data
        data = list(paramSet)
        data.extend([mRNA_ss_Continuous_TF0,mRNA_ss_Continuous_TF1,FoldChange_mRNA_ContTF1_vs_ContTF0,mRNA_AUC_basalSubtracted_Pulsatile,mRNA_AUC_basalSubtracted_Sustained,PSR,mRNA_AUC_Pulsatile,mRNA_AUC_Sustained])
        data_oneRowPerParamSet_thisTopo.append(data)

        # [Optional] Final Operations for Plot Timecourse
        if Toggle_PlotTimecourses:

            # Match y limits between Sustained and Pulsatile
            y_limits_mRNA = ( min([ax[5,0].get_ylim()[0],ax[5,1].get_ylim()[0]]), max([ax[5,0].get_ylim()[1],ax[5,1].get_ylim()[1]]) )
            ax[5,0].set_ylim(y_limits_mRNA)
            ax[5,1].set_ylim(y_limits_mRNA)
            for ii in [1,2,3,4]:
                y_limits_PromoterState = ( min([ax[ii,0].get_ylim()[0],ax[ii,1].get_ylim()[0]]), max([ax[ii,0].get_ylim()[1],ax[ii,1].get_ylim()[1]]) )
                rho = 0.05
                y_limits_PromoterState = ( y_limits_PromoterState[0]-rho*y_limits_PromoterState[0], y_limits_PromoterState[1]+rho*y_limits_PromoterState[1] )
                ax[ii,0].set_ylim(y_limits_PromoterState)
                ax[ii,1].set_ylim(y_limits_PromoterState)
                
            # Set x limits
            if Toggle_ClipTimeWindow:
                tend_clip = t_EndStimulation + 10
                ax[0,0].set_xlim([t[0],tend_clip])
                
            # y axis labels
            ax[0,0].set_ylabel("TF", fontsize=6)
            ax[1,0].set_ylabel("I", fontsize=6)
            ax[2,0].set_ylabel("P", fontsize=6)
            ax[3,0].set_ylabel("A", fontsize=6)
            ax[4,0].set_ylabel("R", fontsize=6)
            ax[5,0].set_ylabel("mRNA", fontsize=6)
    
            # Title
            fig.suptitle(f"Topo ID: {topoID} | Param ID: {paramID} | PSR = {PSR:.3g}",fontsize=6)
        
            # Set Figure Size
            fig.set_size_inches(10/2.54, 10/2.54)
            fig.tight_layout()
            fig.subplots_adjust(wspace=0.1)
            
            # Save Figure
            # figname = 'Timecourse_Dynamics_topo_' + str(topoID) + '_paramID_' + str(paramID) + '.svg'
            # fig.savefig(os.path.join(outDir,figname), bbox_inches='tight')
            figname = 'Timecourse_Dynamics_topo_' + str(topoID) + '_paramID_' + str(paramID) + '.png'
            fig.savefig(os.path.join(outDir,figname), dpi=150, bbox_inches='tight')
            plt.close(fig)
            
    # ------------------------------------------------
    # Save out data
    # ------------------------------------------------ 
    data_oneRowPerParamSet_thisTopo = pd.DataFrame(data_oneRowPerParamSet_thisTopo, columns=headers_data_oneRowPerParamSet)
    data_oneRowPerParamSet_thisTopo.to_csv(os.path.join(outDir,'data_oneRowPerParamSet_topoID_' + str(topoID) + '.csv')) 
            
    # ------------------------------------------------
    # Configuration-level Analysis
    #   Compute: 'num_ParamSets', 'Fraction_Activator', 'Fraction_Repressor', 'Fraction_NoResponse', 'Fraction_PulseFiltering_And_Activator','Fraction_PulseBoosing_And_Activator'
    # ------------------------------------------------
    
    num_ParamSets = len(data_oneRowPerParamSet_thisTopo)
    
    # [1] Compute Fraction of Activfator/Repressor/Non-Responsive Param Sets
    ParamSets_Activator = data_oneRowPerParamSet_thisTopo['FoldChange_mRNA_ContTF1_vs_ContTF0'].values>Cutoffs_Activator_Repressor[1]
    ParamSets_Repressor = data_oneRowPerParamSet_thisTopo['FoldChange_mRNA_ContTF1_vs_ContTF0'].values<Cutoffs_Activator_Repressor[0]
    ParamSets_NoResponse = ~ParamSets_Activator & ~ParamSets_Repressor

    frac_activatorParamSets = np.sum(ParamSets_Activator)/num_ParamSets
    frac_repressorParamSets = np.sum(ParamSets_Repressor)/num_ParamSets
    frac_noResponseParamSets = np.sum(ParamSets_NoResponse)/num_ParamSets

    # [2] Compute Fraction Pulse Boosting or Pulse Filtering
    # Fraction that are (1A) Pulse Boosting or (1B) Pulse Filtering AND (2) activators in continuous TF presence AND (3) are activators or non-responsive to both dynamic inputs
        # 1A: PSR > Cutoffs_PulseBoosting_PulseFiltering[1]
        # 1B: PSR < Cutoffs_PulseBoosting_PulseFiltering[0]
        # 2: FoldChange_mRNA_ContTF1_vs_ContTF0>Cutoffs_Activator_Repressor[1]
        # 3: mRNA_AUC_basalSubtracted_Pulsatile>0 AND mRNA_AUC_basalSubtracted_Sustained>=0
    ParamSets_PulseBoosting_And_Activator = (data_oneRowPerParamSet_thisTopo['PSR'] > Cutoffs_PulseBoosting_PulseFiltering[1]) & ParamSets_Activator & ((data_oneRowPerParamSet_thisTopo['mRNA_AUC_basalSubtracted_Pulsatile']>=0) & (data_oneRowPerParamSet_thisTopo['mRNA_AUC_basalSubtracted_Sustained']>=0))
    ParamSets_PulseFiltering_And_Activator = (data_oneRowPerParamSet_thisTopo['PSR'] < Cutoffs_PulseBoosting_PulseFiltering[0]) & ParamSets_Activator & ((data_oneRowPerParamSet_thisTopo['mRNA_AUC_basalSubtracted_Pulsatile']>=0) & (data_oneRowPerParamSet_thisTopo['mRNA_AUC_basalSubtracted_Sustained']>=0))
    frac_PulseBoosting_And_Activator = np.sum(ParamSets_PulseBoosting_And_Activator)/num_ParamSets
    frac_PulseFiltering_And_Activator = np.sum(ParamSets_PulseFiltering_And_Activator)/num_ParamSets
    
    data_oneRowPerConfig_thisTopo = [topoID,num_ParamSets,
                                     frac_activatorParamSets,frac_repressorParamSets,frac_noResponseParamSets,
                                     frac_PulseFiltering_And_Activator,frac_PulseBoosting_And_Activator]
    
    # [Optional] Compute Parameter Preferences
    if Toggle_ComputeParameterPreferences:
        # Compute Median of Each Param in Each Group
        for paramName in ['k01_0','k02_0','k03_0','k10_0','k12_0','k13_0','k20_0','k21_0','k23_0','k30_0','k31_0','k32_0',
                            'epsilon_01_B','epsilon_02_B','epsilon_03_B','epsilon_10_B','epsilon_12_B','epsilon_13_B','epsilon_20_B','epsilon_21_B','epsilon_23_B','epsilon_30_B','epsilon_31_B','epsilon_32_B',
                            'k_transcrip_0','k_transcrip_max','d_mRNA','Kd_TF','n_TF']:
            P = data_oneRowPerParamSet_thisTopo[paramName].values
            # Convert to log param if applicable
            if not (min(P)==max(P)) and paramName not in ['n_TF']:
                P = np.log10(P)
            # Loop thru each Group and get median(P)
            for groupBoolean, groupName in zip([ParamSets_PulseFiltering_And_Activator,ParamSets_PulseBoosting_And_Activator],['PulseFiltering','PulseBoosting']):
                if not (min(P)==max(P)): # Perform Analysis IF Parameter is Varied
                    P_Group = P[groupBoolean]
                    if len(P_Group) > 0:
                        P_median = np.median(P_Group)
                    else: # If Group Size is 0 --> set to nan
                        P_median = np.nan
                else: # IF Parameter is NOT Varied --> set to nan
                   P_median = np.nan
                    
                # Append to data_oneRowPerConfig_thisTopo
                data_oneRowPerConfig_thisTopo.append(P_median)
                
                # Update headers (first iteration only)
                if Flag_autogenerateHeaders:
                    headers_data_oneRowPerConfig.append('Median_ParamName_in_GroupName'.replace('ParamName',paramName).replace('GroupName',groupName))
    
        Flag_autogenerateHeaders = False # done generating headers
            
        
        
    # ------------------------------------------------
    # Log Data
    # ------------------------------------------------      
    data_oneRowPerConfig.append(data_oneRowPerConfig_thisTopo)
    
    end_TopoTimer = timer()
    print('Completed: topoID ', topoID, ', with last paramID ', paramID, ' ... Execution Time [sec]: ', (end_TopoTimer-start_TopoTimer), flush=True)
    
    
# ------------------------------------------------
# Save out data
# ------------------------------------------------ 
data_oneRowPerConfig = pd.DataFrame(data_oneRowPerConfig, columns=headers_data_oneRowPerConfig)
data_oneRowPerConfig.to_excel(os.path.join(outDir,'data_oneRowPerConfig.xlsx')) 