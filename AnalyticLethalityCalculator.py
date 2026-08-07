import numpy as np

from datetime import datetime, timedelta
import matplotlib.pyplot as plt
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


def CalculateKillRateHill(TcellAge,phi,Kmax):
    return(  Kmax*( TcellAge*phi*phi)/(0.4+phi*phi) )  ## Note: For simplicity, I am starting Kill rate at zero!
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


def analyticSolve(N, b, phi,patientData):
    if(N!=np.round(N) | N<3):
        print("N should be an int greater than 2")
    if(b!=np.round(b) | b<1):
        print("N should be an int greater than 0")

    DesignMatrix= -np.eye(N+2)
    RHS= np.zeros((N+2,1))
    RHS[0,0]=-1

    for n in range(0,N):
        k=CalculateKillRateHill(n/N,phi,patientData["Kmax"])
        p=MitosisRate(n/N,phi,patientData["Pmax"])
        q=ActivationInducedDeathRate(n/N,phi,patientData["Qmax"])
        DesignMatrix[n+1,n] = p/(p+q)
        if(n+b<N+1):
            DesignMatrix[n+b,n] += p/(p+q)
        DesignMatrix[N+1,n] += k/(p+q)
 
    result=  np.linalg.solve(DesignMatrix, RHS)
    return(result)







## Set up the parameters.  If you are running experiments, something else will go here.
TPop=50
CPop=4800
AntigenTypes=2


patientData=dict()  ## This is a dictionary object containing all the parameters.
                    ## Some of these parameters should vary by object.
                    ## Some of these parameters should probably stay locked in place.
patientData["Kmax"]=0.06
patientData["Pmax"]=0.5
patientData["Qmax"]=0.2
patientData["MotherAgeRate"]=0.035
patientData["DaughterAgeRate"]=0.15
patientData["ContactRate"]=1.0  ##the number of collisions per time step, assume a 1 T cell and 1 Cancer cell.
patientData["DecayRate"]=0.0  ## The background decay rate of T-cells
patientData["RefactTimeScale"]=0.00


N=20
PhiTargs=np.linspace(0,1,N+1)

result=analyticSolve(N, 1, 0.7,patientData)

print(result)

plt.plot(result) 
plt.xlabel("generation")
plt.ylabel("Cells")
plt.show()