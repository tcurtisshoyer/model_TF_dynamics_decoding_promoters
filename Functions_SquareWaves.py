# -*- coding: utf-8 -*-
"""
Created on Fri Mar 21 05:43:52 2025

@author: tcsho
"""

import numpy as np

# Square Wave Functions

#%% Square Wave Function
# Returns f(t)
# Compare to: scipy.signal.square(t, duty=0.5)
def func_SquareWave(t,
             Num_Pulses,Width_Pulse_On,Width_Pulse_Off,
             Width_PreStimulationRest,
             Amplitude_On,Amplitude_Off):
    
    # Pre-Stimulation Rest
    if (t<=Width_PreStimulationRest):
        ft = Amplitude_Off
        
    # Post-Stimulation Rest
    elif (t>=(Width_PreStimulationRest + Num_Pulses*(Width_Pulse_On+Width_Pulse_Off))):
        ft = Amplitude_Off
        
    # Stimulation Phase
    else:
        t_elapsedStimulation = t - Width_PreStimulationRest
        if (t_elapsedStimulation%(Width_Pulse_On+Width_Pulse_Off)<Width_Pulse_On):
            ft = Amplitude_On
        else:
            ft = Amplitude_Off
            
    return ft  

#%% Function that returns Start Time, End Time, and Amplitude for Discontinuities of Square Wave
# Use for piece-wise simulation of ODE system with discontinuous time-dependent constants/input,  e.g. for use with GillesPy2 and scipy.integrate
def getEvents_SquareWave02(Width_PostStimulationRest,
             Num_Pulses,Width_Pulse_On,Width_Pulse_Off,
             Width_PreStimulationRest,
             Amplitude_On,Amplitude_Off):
    
    Event_Start = []
    Event_End = []
    Event_Values = []
    
    # First Event is Pre-Stimulation Rest
    if Width_PreStimulationRest>0:
        Event_Start.append(0) 
        Event_End.append(Width_PreStimulationRest)
        Event_Values.append(Amplitude_Off)

    for n in range(Num_Pulses):
        # ON Pulse
        t_trigger = Width_PreStimulationRest + n*(Width_Pulse_On+Width_Pulse_Off)
        Event_Start.append(t_trigger) 
        Event_End.append(t_trigger+Width_Pulse_On)
        Event_Values.append(Amplitude_On)
        
        # Record Time at Start of Stimulation Phase
        if n==0:
            t_StartStimulation = Event_Start[-1]

        # OFF Pulse (except after last pulse)
        if n<Num_Pulses-1:
            t_trigger = Width_PreStimulationRest + n*(Width_Pulse_On+Width_Pulse_Off) + Width_Pulse_On
            Event_Start.append(t_trigger) 
            Event_End.append(t_trigger+Width_Pulse_Off)
            Event_Values.append(Amplitude_Off)
        
        # Record Time at End of Stimulation Phase
        if n==Num_Pulses-1:
            t_EndStimulation = Event_End[-1]
            
    # Last Event is Post-Stimulation Rest
    t_trigger = Event_End[-1]
    Event_Start.append(t_trigger) 
    tend = t_trigger + Width_PostStimulationRest
    Event_End.append(tend)
    Event_Values.append(Amplitude_Off)
    
    # Compute Stats
    Period = (Width_Pulse_On+Width_Pulse_Off)
    DutyCycle = Width_Pulse_On/(Width_Pulse_On+Width_Pulse_Off)
    AUC = np.sum( (np.array(Event_End)-np.array(Event_Start))*np.array(Event_Values) )
    
    return Event_Start, Event_End, Event_Values, t_StartStimulation, t_EndStimulation, Period, DutyCycle, AUC