import numpy as np

import plotly
import plotly.express as px
import pandas
#import os
from datetime import datetime, timedelta
import matplotlib.pyplot as plt
#import networkx as nx
import random


def CalculateVelcro(Tcell,CancerCell):

    return(np.dot(Tcell,CancerCell))
    pass


def CalculateKillRate(TcellAge,phi):
    return(  0.06*( (0.01+TcellAge)*phi) )
    pass


def MitosisRate(TcellAge,phi):
    return( 0.5*( (1.0-TcellAge)*phi)  )
    pass


def deathRate(TcellAge,phi):
    return(0.2*(TcellAge*phi))
    pass





def doEvent(TcellAge, Tcell,CancerCell):

    phi=CalculateVelcro(Tcell,CancerCell)
    k= CalculateKillRate(TcellAge,phi)
    p= MitosisRate(TcellAge,phi)
    qk = deathRate(TcellAge,phi)
    qM = deathRate(TcellAge,phi)
        ##calculate This collisions Parameters.

    if(1.0-qk-p<0):
        print("Oh no! impossible probabilities!")
    
    randA= random.random()
    randB= random.random()
    
    returnme= [1,1]

    if(randA<k):
        returnme[1]=0

    if(randB<qk):
        returnme[0]=0    ##KillDie
    elif(1-randB<p):
        returnme[0]=2    ##KillMitosis
    
    return(returnme)


def initializeTcells(TPop,AntigenTypes):
    Tcells = np.random.rand(TPop,AntigenTypes)
    longs= np.sum(Tcells,axis=1)
    Tcells=Tcells/longs.reshape(TPop,1)
    return(Tcells)


def initializeTcellsDumb(TPop,AntigenTypes):
    Tcells = np.linspace(0.05,1,TPop).reshape(TPop,1)
    Tcells=np.hstack( (Tcells,np.zeros((TPop,AntigenTypes-1))))
    return(Tcells)

def initializeTcellAges(TPop):
    TcellAges = 0.1*np.random.rand(TPop,1)
    return(TcellAges)

def initializeCancerCells(CPop,AntigenTypes):
    Ccells = np.random.rand(CPop,AntigenTypes)
    longs= np.sum(Ccells,axis=1)
    Ccells=Ccells/longs.reshape(CPop,1)
    return(Ccells)


def initializeCancerCellsDumb(CPop,AntigenTypes):
    Ccells = 0.1*np.ones( (CPop,1))
    Ccells= np.hstack( (Ccells,np.zeros((CPop,AntigenTypes-1))))
    return(Ccells)

def initializeCancerCellsClustered(CPop,AntigenTypes):
    Ccells = 0.1*np.random.randn(CPop,2)+0.2
    Ccells = (Ccells>0.0)*Ccells+0.000001; 
    Ccells= np.hstack( (Ccells,np.zeros((CPop,AntigenTypes-2))))
    return(Ccells)


def runGillespieSimulation():

    currentTime=0
    ContactRate=1
    decayRate=0.1

    totalSteps=1
    TPop=40
    CPop=35500
    AntigenTypes=3

    Tcells=initializeTcellsDumb(TPop,AntigenTypes)
    TcellAges=initializeTcellAges(TPop)
    TcellBarcodes=np.linspace(1, TPop, TPop,dtype=int).reshape(TPop,1)-1

    CancerCells=initializeCancerCellsDumb(CPop,AntigenTypes)

    timeVector=[0]
    Tvector=[TPop]
    Cvector=[CPop]
    MeanAExpression=[0.5]


    ticks=0

    print("Initialized")
    while((totalSteps<399999) & (TPop>3) & (CPop>3)):

        TotalRate= ContactRate*CPop*TPop+ decayRate*TPop  ##I can cancel and simplify TPop... but for now explict is clearer.
        
        coinFlip=random.random()*TotalRate

        if(coinFlip<decayRate*TPop):
            ## A T-cell decays!
            Taddress= random.randint(1, TPop)-1 #Pick a random cell.
            Tcells=np.delete(Tcells, Taddress, axis=0)
            TcellAges=np.delete(TcellAges,Taddress,axis=0) #Death from old age
            TPop=TPop-1       
            result= (0,1) 
        else:
            ##A T-cell collides with a Cancer cell!
            Taddress= random.randint(1, TPop)-1 # We select our
            Caddress= random.randint(1, CPop)-1 # lucky contestants.

            result= doEvent(TcellAges[Taddress],Tcells[Taddress],CancerCells[Caddress]) #What are results?

            #Now we implement the results of the collision event.
            if(result[1]==0):  #A cancer cell is killed.
                CancerCells=np.delete(CancerCells, Caddress, axis=0)
                CPop=CPop-1


            if(result[0]==0):  # A T-cell dies of exhaustion/use.
                Tcells=np.delete(Tcells, Taddress, axis=0)
                TcellAges=np.delete(TcellAges,Taddress,axis=0)
                TPop=TPop-1

            if(result[0]==2):   #A T-cell duplicates (Perfectly)
                Tcells=np.vstack( (Tcells, Tcells[Taddress]))
                TcellAges=np.vstack( (TcellAges,TcellAges[Taddress]+0.02 ))
                TcellAges[Taddress]=TcellAges[Taddress]+0.1
                TcellBarcodes=np.vstack( (TcellBarcodes,TcellBarcodes[Taddress]))
                TPop=TPop+1

        #We step our timer forward now.
        currentTime=currentTime-np.log(random.random())/TotalRate  ## Increment time by an appropriate amount
                                            ## In a Gillespie kind of manner.
        
        if( (result[0]!=1) | (result[1]!=1) ):
            #If SOMETHING CHANGED, then record the change.
            timeVector.append(currentTime)
            Tvector.append(TPop)
            Cvector.append(CPop)
            if(TPop>1):
                MeanReceptorExpression=np.mean(Tcells,0)
                MeanAExpression.append(MeanReceptorExpression[0])
            elif(TPop==1):
                 MeanAExpression.append(Tcells[0])
            else:
                 MeanAExpression.append(0)
            totalSteps+=1    
        
        ticks+=1
        if(ticks%1024==0):#Output an update every so often, so that the controller can see what's up.
            print(ticks)
            print("Tpop:",TPop)
            print("Cpop:",CPop)
        
    
    plt.plot(timeVector,Tvector) 
    plt.plot(timeVector,Cvector) 
    plt.legend(["CAR-T cell", "Cancer"])
    plt.xlabel("time")
    plt.show()


    plt.plot(np.linspace(0,totalSteps,totalSteps),Tvector) 
    plt.plot(np.linspace(1,totalSteps,totalSteps),Cvector) 
    plt.legend(["CAR-T cell", "Cancer"])
    plt.xlabel("Steps")
    plt.show()

    plt.plot(timeVector,MeanAExpression) 
    plt.legend(["Mean Phi value"])
    plt.xlabel("time")
    plt.show()



runGillespieSimulation()
