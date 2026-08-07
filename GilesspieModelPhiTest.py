import numpy as np

import plotly
import plotly.express as px
import pandas
#import os
from datetime import datetime, timedelta
import matplotlib.pyplot as plt
#import networkx as nx
import random


## This version of the code has constant decay of T-cells, AND Finite recfactory time.
## This model does NOT model toxicity explicitly.


def CalculatePhi(Tcell,CancerCell): 
    return(np.dot(Tcell,CancerCell)) 
                ##The binding strength is the Dot product of the two vectors. 
                #That is  R1*A1+ R2*A2 + R3*A3+.....Rk*Ak.
                #We count how much antigen each receptor can find, and multiply by the amount of that recptor, then sum.
    pass

def CalculateKillRate(TcellAge,phi,Kmax):
    return(  Kmax*( TcellAge*phi) )  ## Note: For simplicity, I am starting Kill rate at zero!
                                    ##Kill rate is linear in age, and binding strenth
    pass


def MitosisRate(TcellAge,phi,Pmax):
    return( Pmax*( (1.0-TcellAge)*phi)  )  #Mitosis rate is line in binding, and NEGATIVE linear in age.
    pass


def ActivationInducedDeathRate(TcellAge,phi,Qmax):
    return(Qmax*(TcellAge*phi)) # Death rate is linear in age, and binding strength
    pass


def CalculateRefactory(RefactTimeScale):
    return(-RefactTimeScale*np.log(random.random()))  ##Refactory time is a exponential random variable.
    pass



def contactEvent(TcellAge, Tcell,CancerCell,patientData):  ##This is the function that determines the result of a contact event.

    phi=CalculatePhi(Tcell,CancerCell)
    k= CalculateKillRate(TcellAge,phi,patientData["Kmax"])
    p= MitosisRate(TcellAge,phi,patientData["Pmax"])
    q = ActivationInducedDeathRate(TcellAge,phi,patientData["Qmax"])
        ##calculate This collision's Parameters.

    if(1.0-q-p<0):
        print("Oh no! impossible probabilities!")
    
    randA= random.random()
    randB= random.random() #Roll two dice.
    
    result= [1,1 , phi]  #The deafult result: nothing happens, and we return Phi so that it can be used elsewhere.

    if(randA<k):    ##Determine if my cancer cell dies.
        result[1]=0    

    if(randB<q):
        result[0]=0    ##KillDie
    elif(1-randB<p):
        result[0]=2    ##KillMitosis
    
    return(result)




def runGillespieSimulation(Tcells,TcellAges,CancerCells, patientData,plotMe ):

    currentTime=0
    totalSteps=1
    TPop, TAnt = Tcells.shape
    CPop, CAnt = CancerCells.shape
    RefactoryVector= -np.ones((TPop,1))  ##Initially, every T cell is refactored.


    timeVector=[0]
    Tvector=[TPop]
    Cvector=[CPop]
    
    print("Initialized")
    ticks=0
    ExitStatus=0

    while(ExitStatus==0):


        if(ticks%10000==0):#Output an update every so often, so that the controller can see what's up.
            print("    ",ticks)
            print(currentTime)
            print(Tcells[0,0])
            print("Tpop:",TPop)
            print("Cpop:",CPop)

        TotalRate= patientData["ContactRate"]*CPop*TPop+ patientData["DecayRate"]*TPop  ##I can cancel and simplify TPop... but for now explict is clearer.
        
        coinFlip=random.random()*TotalRate
        #We step out timer forward now.
        currentTime=currentTime-np.log(random.random())/TotalRate  ## Increment time by an appropriate amount
                                            ## In a Gillespie kind of manner.

        if(coinFlip<patientData["DecayRate"]*TPop):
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

            if(RefactoryVector[Taddress]>currentTime):
                continue  ##If the current T cell is still refactoring, then Skill over this collision.

            result= contactEvent(TcellAges[Taddress],Tcells[Taddress],CancerCells[Caddress], patientData) 
            #Run A contact event. Our result is a tuple saying how many CAR T-cells and how many Cancer cells we get back.


            RefactoryVector[Taddress]=currentTime+CalculateRefactory(CalculateKillRate(TcellAges[Taddress],result[2],patientData["RefactTimeScale"]))  

            #Now we implement the results of the collision event.
            if(result[1]==0):  #A cancer cell is killed.
                CancerCells=np.delete(CancerCells, Caddress, axis=0)
                CPop=CPop-1
                            ## If you kill something, set up refactor.


            if(result[0]==0):  # A T-cell dies of exhaustion/use.
                Tcells=np.delete(Tcells, Taddress, axis=0)
                TcellAges=np.delete(TcellAges,Taddress,axis=0)
                TPop=TPop-1

            if(result[0]==2):   #A T-cell duplicates. 
                ##Here we have no drift in antigen receptor expression, just perfect duplication.
                Tcells=np.vstack( (Tcells, Tcells[Taddress]))  ## <<-- imperfect duplication goes here.
                
                TcellAges=np.vstack( (TcellAges,TcellAges[Taddress]+patientData["DaughterAgeRate"] ))  #Daughter cells age
                TcellAges[Taddress]=TcellAges[Taddress]+patientData["MotherAgeRate"] #Note: I know we don't really have a "mother" and "daughter" cell
                                                                    # but for the sake of asymetric aging, it is useful to have labels.  
                RefactoryVector=np.vstack( (RefactoryVector,RefactoryVector[Taddress] ))
                TPop=TPop+1

        
        if( (result[0]!=1) | (result[1]!=1) ):
            #If SOMETHING CHANGED, then record the change.
            timeVector.append(currentTime)
            Tvector.append(TPop)
            Cvector.append(CPop)
            totalSteps+=1    
        
        ticks+=1

        if(currentTime>90):
            ExitStatus=1
        if(TPop==0):
            ExitStatus=2
        if(CPop==0):
            ExitStatus=3


    print("finishedWhile")
    print("CPop",CPop)
    print("TPop",TPop)
    print("ticks",ticks)
    

    if(plotMe==True):
        plt.plot(timeVector,Tvector) 
        plt.plot(timeVector,Cvector) 
        plt.legend(["CAR-T cell", "Cancer"])
        plt.xlabel("time")
        plt.show()

    return(TPop,CPop,currentTime,ExitStatus)






################################################################################################################################

    ###########################ABOVE HERE IS THE GUTS OF THE SIMULATION MODEL####################################

################################################################################################################################

#############################BELOW HERE IS THE "SET UP PARAMETERS, RUN MODEL" DETAILS###########################################

################################################################################################################################


def initializeTcells(TPop,AntigenTypes):        #Initialize our population of T cells. 
    Tcells = np.random.rand(TPop,AntigenTypes)
    longs= np.sum(Tcells,axis=1)
    Tcells=Tcells/longs.reshape(TPop,1)
    return(Tcells)
#This function creates a numpy array where each row represents one T cell, and each column represtents one antigen receptor.  
# If 20% of the antigen receptors on cell 3 are of type 1 then M[3,1]=0.2


def initializeTcellAges(TPop):
    TcellAges = 0.1*np.random.rand(TPop,1)
    return(TcellAges)
##Here we create a vector representing the "ages"(Differentiation status) of all our T-cells at time zero. 
## By default, all cells are fairly young.



def initializeCancerCells(CPop,AntigenTypes): #Initialize our population of Cancer cells.  We need to know the number of cells, and the number of antigens.
    Ccells = np.random.rand(CPop,AntigenTypes)
    longs= np.sum(Ccells,axis=1)
    Ccells=Ccells/longs.reshape(CPop,1)
    return(Ccells)
#This function creates a numpy array where each row represents one Cancer cell, and each column represtents one antigen.  
# If 83% of the antigens on cell 15 are of type 2 then M[15,2]=0.83
# This function uses the null hypothesis and just scatters our cancer cells everywhere through antigen space.

def initializeMonochrome(Pop,AntigenTypes):
    cells = np.ones( (Pop,1))
    cells=np.hstack( (cells,np.zeros((Pop,AntigenTypes-1))))
    return(cells)
##Initialize cells with a basic ass matrix, all ones on Antigen A, zero elsewhere.  
## Can be used for T cells or cancer cells.
## It ain't realistic, but it is good for sanity testing.


def initializeCancerCellsClustered(CPop,AntigenTypes): #Initialize our population of Cancer cells.  We need to know the number of cells, and the number of antigens.
    Ccells = 0.1*np.random.randn(CPop,2)+0.2
    Ccells = (Ccells>0.0)*Ccells+0.000001; 
    Ccells= np.hstack( (Ccells,np.zeros((CPop,AntigenTypes-2))))
    return(Ccells)
#This function creates a numpy array where each row represents one Cancer cell, and each column represtents one antigen.  
# If 83% of the antigens on cell 15 are of type 2 then M[15,2]=0.83
# This function uses the null hypothesis and just scatters our cancer cells everywhere through antigen space.





## Set up the parameters.  If you are running experiments, something else will go here.
TPop=20
CPop=20*2000
AntigenTypes=2
Tcells=initializeMonochrome(TPop,AntigenTypes)
TcellAges=0*initializeTcellAges(TPop)
CancerCells=initializeMonochrome(CPop,AntigenTypes)
print(Tcells)


patientData=dict()  ## This is a dictionary object containing all the parameters.
                    ## Some of these parameters should vary by object.
                    ## Some of these parameters should probably stay locked in place.
patientData["Kmax"]=0.06
patientData["Pmax"]=0.5
patientData["Qmax"]=0.2
patientData["MotherAgeRate"]=0.05
patientData["DaughterAgeRate"]=0.05
patientData["ContactRate"]=1.0  ##the number of collisions per time step, assume a 1 T cell and 1 Cancer cell.
patientData["DecayRate"]=0.0  ## The background decay rate of T-cells
patientData["RefactTimeScale"]=0.00


N=40
PhiTargs=np.linspace(0,1,N+1)
CancerRemain= np.zeros((N+1,1))
CancerRemain[0]=CPop


for indx in range(1,N+1):
    Result= runGillespieSimulation(Tcells*indx/N,TcellAges,CancerCells, patientData,plotMe=False )
    CancerRemain[indx]= Result[1]


plt.plot(PhiTargs,(CPop-CancerRemain)/TPop) 
plt.xlabel("phi")
plt.ylabel("Cancer destroyed per initial T cell")
plt.show()