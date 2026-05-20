# -*- coding: utf-8 -*-
"""
Created on Thu Apr 24 11:05:22 2025

@author: tcsho
"""
import numpy as np
import scipy.linalg

#%% Define Equilibrium Bound Fraction
# Equilibrium Fraction of A bound by B for A + n*B <--> ABn
# In Limit that B_tot >> A_tot
# rho = [AB]eq/[A]tot
def boundFraction_ExcessLimit_Cooperative(Kd,n,B_tot):
    rho = B_tot**n / (Kd**n + B_tot**n)
    # rho = safe_div(B_tot**n, (Kd**n + B_tot**n) )
    return rho

#%% Define ODE System - 4 State Promoter - Constant Input
def ODE_Model_4State_ConstantInput(t,y,kij_0,epsilon_ij_U,epsilon_ij_B,Kd_TF,n_TF,TranscriptionModel,k_transcrip_0,k_transcrip_max,d_mRNA,TF,ft):
    
    P0,P1,P2,P3,mRNA = y
    
    # Active, Nuclear TF Concentration
    TF_act = ft*TF
    
    # rho_B: Bound Fraction for All Promoter States
    rho_B = boundFraction_ExcessLimit_Cooperative(Kd_TF,n_TF,TF_act)
    
    # kij: Transition Rate for Each Promoter State Transition (stored as matrix)
    # kij = kij_0 * (rho_B*epsilon_ij_B + (1-rho_B)*epsilon_ij_U )
    kij = kij_0 * (rho_B*epsilon_ij_B  + (1-rho_B)*epsilon_ij_U)
    
    # Transcription Rate Constant for Regulated Transcription from the Active Promoter State
    if TranscriptionModel == 0:
        # Indpendent on TF occupancy: k_transcrip_max = 1*k_transcrip_max
        k_transcrip_reg = k_transcrip_max*P1
    elif TranscriptionModel == 1:
        # Dependent on TF occupancy, Activator: k_transcrip_max = rho_1_B*k_transcrip_max
        k_transcrip_reg = k_transcrip_max*rho_B*P1
    elif TranscriptionModel == 2:
        # Dependent on TF occupancy, Repressor: k_transcrip_max = (1-rho_1_B)*k_transcrip_max
        k_transcrip_reg = k_transcrip_max*(1-rho_B)*P1
    
    dydt = [-1*(kij[0,1] + kij[0,2] + kij[0,3])*P0 + kij[1,0]*P1 + kij[2,0]*P2 + kij[3,0]*P3,
            -1*(kij[1,0] + kij[1,2] + kij[1,3])*P1 + kij[0,1]*P0 + kij[2,1]*P2 + kij[3,1]*P3,
            -1*(kij[2,0] + kij[2,1] + kij[2,3])*P2 + kij[0,2]*P0 + kij[1,2]*P1 + kij[3,2]*P3,
            -1*(kij[3,0] + kij[3,1] + kij[3,2])*P3 + kij[0,3]*P0 + kij[1,3]*P1 + kij[2,3]*P2,
            (k_transcrip_0 + k_transcrip_reg) - d_mRNA*mRNA]
    
    return dydt