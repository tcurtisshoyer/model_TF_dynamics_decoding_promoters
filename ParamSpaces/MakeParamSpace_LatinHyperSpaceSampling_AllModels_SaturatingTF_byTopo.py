# -*- coding: utf-8 -*-
"""
Created on Thu Apr 24 12:42:18 2025

@author: tcsho
"""

# Make a "full" param set using LHS by assigning the previously constructed LHS samples to each topology in a given topology set

import numpy as np
import pandas as pd
import os

outDirectory = r''

#%% LHS Parameter Space (see MakeLHS_28param_v##.py)
LatinHyperCubeSamples_pd = pd.read_excel('LatinHyperCubeSamples_28param_1000samples_v02_29JUL2025.xlsx', index_col=0) 

#%% Topology Space
ParamSpace_Topo_pd = pd.read_csv('ParamSpace_Topo_Classified_pd_Subset_2_3_4_State_Natural_LessThan3RegTransitions.csv', index_col=0) # Screen 1 (Study 304)
# ParamSpace_Topo_pd = pd.read_csv('ParamSpace_Topo_Classified_pd_Subset_2or3State_NoRepressorTranscr.csv', index_col=0) # Screen 2 (Study 303)

# Select topologies to construct parameter sets for
topoIDs_toGenerate = [4017498,30073, # Pulse Filtering, Screen 1
                      20539,4010964, # Pulse Boosting, Screen 1
                      20386, # Dual Function, Screen 1
                      10001,10002, # Control
                      ]
ParamSpace_Topo_pd = ParamSpace_Topo_pd[ParamSpace_Topo_pd["topoID"].isin(topoIDs_toGenerate)]

#%% Assign Params
ParamSpace_Full_header = ['topoID','topoFamily','paramID',
                          'S0','S1','S2','S3',
                          'T01','T02','T03','T10','T12','T13','T20','T21','T23','T30','T31','T32','TranscriptionModel',
                          'k01_0','k02_0','k03_0','k10_0','k12_0','k13_0','k20_0','k21_0','k23_0','k30_0','k31_0','k32_0',
                          'epsilon_01_B','epsilon_02_B','epsilon_03_B','epsilon_10_B','epsilon_12_B','epsilon_13_B','epsilon_20_B','epsilon_21_B','epsilon_23_B','epsilon_30_B','epsilon_31_B','epsilon_32_B',
                          'epsilon_01_U','epsilon_02_U','epsilon_03_U','epsilon_10_U','epsilon_12_U','epsilon_13_U','epsilon_20_U','epsilon_21_U','epsilon_23_U','epsilon_30_U','epsilon_31_U','epsilon_32_U',
                          'k_transcrip_0','k_transcrip_max','d_mRNA',
                          'Kd_TF','n_TF',
                          'TF']
                         
# Global Parameters
TF = 1E8 # [Conc], set to be Saturating, i.e. (1E7)**(n_min)/((1E7)**(n_min)+(Kd_max)**(1/2)) = 0.999

# Transcription Model Parameters
alpha_0 = 1E-3 # alpha_0 = k_transcrip_0/k_transcrip_max, used to set k_transcrip_0 below

# Old Global Params
# k_transcrip_max = 0.1 # [mrna/min], center of range in [Chen 2020]
# d_mRNA = 0.23 # [1/min], [Antwi 2023]
# k_translat = 5 # [proteins/mrna/min], [Chen 2020]
# d_protein = np.log(2)/(6*60) # t_half = 6 hr, [Antwi 2023]

# Promoter Parameters
# By definition all epsilon_ij_U = 1 because epsilon_ij_B is the varied parameter
epsilon_01_U = 1
epsilon_02_U = 1
epsilon_03_U = 1
epsilon_10_U = 1
epsilon_12_U = 1
epsilon_13_U = 1
epsilon_20_U = 1
epsilon_21_U = 1
epsilon_23_U = 1
epsilon_30_U = 1
epsilon_31_U = 1
epsilon_32_U = 1

for topo in ParamSpace_Topo_pd.itertuples(index=False):
    ParamSpace_Full_thisTopo =[]
    paramID = 0
    for LHSsample in LatinHyperCubeSamples_pd.itertuples(index=False):

        # For each Transition ij: Set kij_0 and epsilon_ij_B based on transition type Tij
        for ij,Tij,log_kij_0,log_epsilon_ij_B in [['01',topo.T01,LHSsample.log_k01_0,LHSsample.log_epsilon_01_B],
                                               ['02',topo.T02,LHSsample.log_k02_0,LHSsample.log_epsilon_02_B],
                                               ['03',topo.T03,LHSsample.log_k03_0,LHSsample.log_epsilon_03_B],
                                               ['10',topo.T10,LHSsample.log_k10_0,LHSsample.log_epsilon_10_B],
                                               ['12',topo.T12,LHSsample.log_k12_0,LHSsample.log_epsilon_12_B],
                                               ['13',topo.T13,LHSsample.log_k13_0,LHSsample.log_epsilon_13_B],
                                               ['20',topo.T20,LHSsample.log_k20_0,LHSsample.log_epsilon_20_B],
                                               ['21',topo.T21,LHSsample.log_k21_0,LHSsample.log_epsilon_21_B],
                                               ['23',topo.T23,LHSsample.log_k23_0,LHSsample.log_epsilon_23_B],
                                               ['30',topo.T30,LHSsample.log_k30_0,LHSsample.log_epsilon_30_B],
                                               ['31',topo.T31,LHSsample.log_k31_0,LHSsample.log_epsilon_31_B],
                                               ['32',topo.T32,LHSsample.log_k32_0,LHSsample.log_epsilon_32_B]]:

            # kij_0 = (Tij==0)*(0) + (Tij>0)*(10**(log_kij_0))
            # Type 0 --> kij_0 = 0
            # Type 1 --> kij_0 = 10**(log_kij_0)
            # Type 2 --> kij_0 = 10**(log_kij_0)
            # Type 3 --> kij_0 = 10**(log_kij_0)
            kij_0 = (Tij==0)*(0) + (Tij>0)*(10**(log_kij_0))
        
            # epsilon_ij_B = (Tij==0)*(1) + (Tij==1)*(1) + (Tij==2)*(10**(log_epsilon_ij_B)) + (Tij==3)*(10**(-1*log_epsilon_ij_B))
            # Type 0 --> epsilon_ij_B = 1
            # Type 1 --> epsilon_ij_B = 1
            # Type 2 --> epsilon_ij_B = 10**(log_epsilon_ij_B)
            # Type 3 --> epsilon_ij_B = 10**(-1*log_epsilon_ij_B)
            epsilon_ij_B = (Tij==0)*(1) + (Tij==1)*(1) + (Tij==2)*(10**(log_epsilon_ij_B)) + (Tij==3)*(10**(-1*log_epsilon_ij_B))
            
            if ij=='01':
                k01_0 = kij_0
                epsilon_01_B = epsilon_ij_B
            elif ij=='02':
                k02_0 = kij_0
                epsilon_02_B = epsilon_ij_B
            elif ij=='03':
                k03_0 = kij_0
                epsilon_03_B = epsilon_ij_B
            elif ij=='10':
                k10_0 = kij_0
                epsilon_10_B = epsilon_ij_B
            elif ij=='12':
                k12_0 = kij_0
                epsilon_12_B = epsilon_ij_B
            elif ij=='13':
                k13_0 = kij_0
                epsilon_13_B = epsilon_ij_B
            elif ij=='20':
                k20_0 = kij_0
                epsilon_20_B = epsilon_ij_B
            elif ij=='21':
                k21_0 = kij_0
                epsilon_21_B = epsilon_ij_B
            elif ij=='23':
                k23_0 = kij_0
                epsilon_23_B = epsilon_ij_B
            elif ij=='30':
                k30_0 = kij_0
                epsilon_30_B = epsilon_ij_B
            elif ij=='31':
                k31_0 = kij_0
                epsilon_31_B = epsilon_ij_B
            elif ij=='32':
                k32_0 = kij_0
                epsilon_32_B = epsilon_ij_B
        
        # k_transcrip_max
        log_k_transcrip_max = LHSsample.log_k_transcrip_max
        k_transcrip_max = 10**(log_k_transcrip_max)
        
        # d_mRNA
        log_d_mRNA = LHSsample.log_d_mRNA
        d_mRNA = 10**(log_d_mRNA)
        
        # Kd_TF
        log_Kd_TF = LHSsample.log_Kd_TF
        Kd_TF = 10**(log_Kd_TF)
        
        # n_TF
        lin_n_TF = LHSsample.lin_n_TF
        n_TF = lin_n_TF
        
        # k_transcrip_0
        # alpha_0 = k_transcrip_0/k_transcrip_max
        k_transcrip_0  = k_transcrip_max * alpha_0 # [mrna/min]
        
        # Log All Params
        paramID +=1
        theseParams = [topo.topoID,topo.topoFamily,paramID,
                        topo.S0,topo.S1,topo.S2,topo.S3,
                        topo.T01,topo.T02,topo.T03,topo.T10,topo.T12,topo.T13,topo.T20,topo.T21,topo.T23,topo.T30,topo.T31,topo.T32,topo.TranscriptionModel,
                        k01_0,k02_0,k03_0,k10_0,k12_0,k13_0,k20_0,k21_0,k23_0,k30_0,k31_0,k32_0,
                        epsilon_01_B,epsilon_02_B,epsilon_03_B,epsilon_10_B,epsilon_12_B,epsilon_13_B,epsilon_20_B,epsilon_21_B,epsilon_23_B,epsilon_30_B,epsilon_31_B,epsilon_32_B,
                        epsilon_01_U,epsilon_02_U,epsilon_03_U,epsilon_10_U,epsilon_12_U,epsilon_13_U,epsilon_20_U,epsilon_21_U,epsilon_23_U,epsilon_30_U,epsilon_31_U,epsilon_32_U,
                        k_transcrip_0,k_transcrip_max,d_mRNA,
                        Kd_TF,n_TF,
                        TF]
        
        ParamSpace_Full_thisTopo.append(theseParams)
        
    # Create Data Frame
    ParamSpace_Full_thisTopo_pd = pd.DataFrame(ParamSpace_Full_thisTopo, columns=ParamSpace_Full_header)
    ParamSpace_Full_thisTopo_pd.to_csv(os.path.join(outDirectory,'ParamSpace_Full_LHS_topoID_' + str(topo.topoID) + '.csv'))