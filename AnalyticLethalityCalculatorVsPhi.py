import numpy as np

from datetime import datetime, timedelta
import matplotlib.pyplot as plt
import random

plt.rcParams["text.usetex"] = True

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
    return(  Kmax*( TcellAge*phi*phi)/(0.3+phi*phi) )  ## Note: For simplicity, I am starting Kill rate at zero!
                                    ##Kill rate is linear in age, and binding strenth
    pass


def MitosisRate(TcellAge,phi,Pmax):
    return( Pmax*( (1.0-TcellAge)*phi)  )  #Mitosis rate is line in binding, and NEGATIVE linear in age.
    pass

def MitosisRateHill(TcellAge,phi,Pmax):
    return( Pmax*( (1.0-TcellAge)*20*phi*phi*phi)/(0.1+phi*phi*phi)  )  #Mitosis rate is line in binding, and NEGATIVE linear in age.
    pass

def ActivationInducedDeathRateHill(TcellAge,phi,Qmax):
    return(Qmax*(TcellAge*20*phi*phi*phi)/(0.5+20*phi*phi*phi)) # Death rate is linear in age, and binding strength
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
        k=CalculateKillRate(n/N,phi,patientData["Kmax"])
        p=MitosisRate(n/N,phi,patientData["Pmax"])
        q=ActivationInducedDeathRateHill(n/N,phi,patientData["Qmax"])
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
patientData["Kmax"]=0.6
patientData["Pmax"]=0.4
patientData["Qmax"]=0.3
patientData["MotherAgeRate"]=0.035
patientData["DaughterAgeRate"]=0.15
patientData["ContactRate"]=1.0  ##the number of collisions per time step, assume a 1 T cell and 1 Cancer cell.
patientData["DecayRate"]=0.0  ## The background decay rate of T-cells
patientData["RefactTimeScale"]=0.00


N=20
PhiTargs=np.linspace(0,1,N+1)

totalKills= 0*PhiTargs;
kRate= 0*PhiTargs;
pRate= 0*PhiTargs;
qRate= 0*PhiTargs;
iii=0;

for phi in PhiTargs :
    print(phi)
    result=analyticSolve(N, 1, phi ,patientData)
    totalKills[iii]= result[N+1];
    kRate[iii]=CalculateKillRate(0.5,phi,patientData["Kmax"])
    pRate[iii]=MitosisRate(0.5,phi,patientData["Pmax"])
    qRate[iii]=ActivationInducedDeathRateHill(0.5,phi,patientData["Qmax"])
    print(result)
    iii+=1;



plt.subplot(2,1,1);
plt.ylim(0,3500)
plt.plot(PhiTargs,totalKills) 
plt.ylabel("Total Cells Killed")

plt.subplot(2,1,2);
plt.xlabel("$\phi$ Value")
plt.ylabel("Rate")
plt.plot(PhiTargs,kRate,label= '$k(\phi,s=0.5)$') 
plt.plot(PhiTargs,pRate,label= '$p(\phi,s=0.5)$') 
plt.plot(PhiTargs,qRate,label= '$q(\phi,s=0.5)$')  

plt.legend()
plt.show()