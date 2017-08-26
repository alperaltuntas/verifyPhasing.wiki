# Modeling ASM and ADCIRC++ in Promela

To verify the correctness of the phasing mechanism which is crucial for the correctness of the ASM technique, we model ADCIRC++'s timestepping routine in Promela, a C-like modeling language that is interpreted by SPIN. 


## Parent and Child Domains
We represent these domains in Promela using compound types. The declaration of the compound type Domain, which only includes a boolean member designating whether the domain has completed its current phase, is followed by a definition of array of domains with two entries: The first is the parent and the second is the child. For convenience we also define two macros ```iparent``` and ```ichild``` to refer to the array indices corresponding to these domains.

```
\begin{figure}[h]
\begin{lstlisting}
typedef Domain{
  bool phaseCompleted = true;
}

Domain domains[2]; // Array of domains

#define iparent 0
#define ichild 1
```


Other domain properties that we explicitly incorporate in the verification model are the nodal quantities to be copied from the parent domain to the child domain during an ASM run. These quantities are water surface elevations, wet/dry states, velocities, and wind forcing parameters. We refer to these as critical quantities. 

In the verification model, we represent these quantities in a highly abstract manner. For each critical quantity, we define a single global variable. These global variables are of type ```byte``` (which can take any integer value between 0 and 255), and each variable represents the entire state of both domains for a particular critical quantity. More precisely, these variables represent the version difference between the states of parent and the child quantities.

```
byte cq_elevation = 0;
byte cq_wetdry = 0;
byte cq_velocity = 0;
byte cq_wind = 0;
```

## Timestepping Routines

At every ADCIRC++ timestep, several computational routines are called in sequence to compute the nodal quantities of a domain. We represent these routines collectively in an inline, called ```exec_routine(i)```. The argument of the inline specifies the routine to be executed. Note that the syntaxes of if- and do-statements in Promela resembles Dijkstra's Guarded Command Language. The statements followed by ```::``` in these constructs are called guards, and the statements following a guard may be executed only if that guard evaluates to true. Thus, the if-statement encompassing the entire ```exec\_routine(i)``` is there so that a call to the inline only executes the i.th routine of the timestep. Also note that the keyword ```->``` following the guards is a syntactic sugar for the statement seperator ```;```.

```
inline exec_routine(i){
  if
  :: i==0 -> // Routine 0: Timestep initialization
      modify(cq_wind);
      copy(cq_wind,0);
      copy(cq_elevation,0);
      copy(cq_velocity,0);

  :: i==1 -> // Routine 1: GWCE Assembly
      skip;

  :: i==2 -> // Routine 2: GWCE Solver
      modify(cq_elevation);
      copy(cq_elevation,0);

  :: i==3 -> // Routine 3: Wet/Dry Algm (1st half)
      modify(cq_elevation);
      modify(cq_wetdry);
      copy(cq_wetdry,1);

  :: i==4 -> // Routine 4: Wet/Dry Algm (2nd half)
      modify(cq_wetdry);
      copy(cq_wetdry,0);

  :: i==5 -> // Routine 5: Momentum Eqns Solver
      modify(cq_velocity);
      copy(cq_velocity,0);
  fi
}
```

These routines in the actual ADCIRC++ code contain complex numerical and logical operations carried out over the entire computational grid to obtain the time history of nodal quantities. In the verification model, however, we abstract away from the computational aspects and only incorporate two aspects of these routines: (1) The control points at which the critical quantities are updated, i.e., re-assigned (in both parent and child domains) and (2) the control points at which these quantities are copied from parent to child, by the child. These critical operations are represented in the routines by two inlines, ```modify``` (or **write**) and ```copy```, called within the timestep routines. 

Before describing the timestep routines further, we look at ```modify``` and ```copy``` inlines operating on the critical quantities. The control points where the inline ```modify``` is called correspond to the locations in the actual code where the critical quantities are updated (through re-assignment). In our verification model, a call to inline ```modify``` by parent increments the global variable associated with the critical quantity that's being updated in the actual code. A call by child, however, decrements the global variables. Thus, these global variables keep a record of ``version difference'' between the critical quantities of the parent and child. The incrementation and decrementation operations are carried out atomically, so no race condition exists on these global variables. 

Similarly, the inline ```copy``` is a high-level absraction of the actual copy operation (from parent to child). The inline actually does not copy any information. Instead, for the child domain, a macro named ```CHECK\_SAFETY``` is executed to check various safety properties. The argument ```threshold``` specifies maximum allowable phase differences between the child domain and parent domain quantities when copy operation is carried out. Normally, the threshold needs to be zero. In other words, the value that the child gets from its parent at phase p must be the same as the value that the parent has computed when the parent was at the same location. However, there is an exception: The copied values for the intermediate wet/dry states (during the first half of the wetting and drying algorithm) may be from the next stage (the second half of the wetting and drying algorithm). Thus, the threshold, which is the second argument of ```copy``` is zero for all of the computational routines, except for the routine representing the first half of the wetdry algorithm.

```
inline modify(var){
  if
  :: isParent() -> var++;
  :: else -> var--;
  fi
}

inline copy(var,threshold){
  if
  :: isParent() -> skip;
  :: else -> CHECK_SAFETY;
  fi
}
```


We now return to the timestepping inline and the routines in it. In the first routine, which is the timestep initialization routine, the critical quantities, elevation and velocity, are copied from parent to child to calculate the error indicator along the child domain interface. Additionally, the wind forcing parameters computed by the parent are copied by the child over the entire child domain. In the second routine, which is the GWCE assembly routine, none of the critical quantities gets modified or copied. Nevertheless, we specify it explicitly because the routine takes a lot of time to execute and so it might be helpful to see the phase it is being included in. The third routine, the GWCE solver, is where the water surface elevations are computed. In this routine the child domain copies the water surface elevations from its parent along its interface. In the next routine, the first half of the wet/dry algorithm is executed and the wet/dry states are updated. Additionally, the water surface elevations of nodes that are determined to be dry are updated in this routine as well. At the end of the routine, the child domain copies the wet/dry states of parent along its interface to enforce its intermediate wet/dry states. Following the wetting and drying algorithm, the final routine, the momentum equations solver, is executed to update the remaining critical quantity: nodal velocities. Similarly, child domain copies the velocities of its patch boundary nodes from the parent during the execution of this routine.

## Phasing and Concurreny

The entry point of the verification model is an initial process. Within this initial process, we first call the inline ```determinePhases()``` to arrange the computational routines by grouping them into phases where each phase contains one or more consecutive routines. The inline ```determinePhases()``` makes this arrangement by non-deterministically specifying the routines that correspond to a phase beginning. Arranging the phases non-deterministically allows us to check all possible phase arrangements. Another decision made in this inline is whether a phase is concurrent, i.e., whether it can be executed concurrently by the parent while the child is executing the previous phase. If a phase is not concurrent, then the parent waits for its children to catch up before entering into that phase. 

```
init{
  determinePhases();
  atomic{
    run execute(iparent);
    run execute(ichild);
  }
}
```

The inline ```determinePhases()``` stores these decisions in two global arrays of booleans of size ```NR```, which is the total number of routines of the timestep. The i.th element of the first array, called ```phaseBegins```, indicates whether the beginning of the i.th routine corresponds to a phase beginning. The i.th element of the second array, called ```phaseConcurrent```, indicates whether the parent can start executing the phase that starts with the i.th routine while its child is executing the previous phase. 

Once the phases are determined, we activate two concurrent instances of a process, named ```execute```, that represents the execution of a model simulation for a given domain. Activating the execution processes of the parent and child within an atomic block makes sure that they are initialized at the same time. The execution of the processes, however, are concurrent, i.e., interleaved and non-deterministic. Since the ```execute``` process  calls the ```exec_step``` inline, which corresponds to a single timestep execution, infinitely many times, we model all possible execution sequences.
 
```
proctype execute(byte domainID){
  do
  :: exec_step(domains[domainID]);
  od
}
```


The inline ```exec_step```, which represents one complete timestep execution, consists of a for-loop that loops over all of the timestep routines. Before and after calling the i.th routine, the inlines ```phase_check``` and ```phase_notify``` are called, respectively.


```
// Executes one timestep
inline exec_step(domain){
  byte i=0;
  for (i:0..nr-1) {
    phase_check(domain,i);
    exec_routine(i)
    phase_notify(domain,i);
  }
}
```

The inline ```phase\_check``` first determines whether i.th routine actually starts a new phase. If not, it just skips. Otherwise, it checks whether the domain is ready to engage in its new phase by evaluating several criteria. The global variable ```dp``` is used in this inline to determine and keep track of phase difference between parent and child. If ```dp==0```, both domains are in the same phase. If ```dp>1```, the parent is ahead of its child by at least 1 phase, etc. For parent, the primary criterion to enter into the new phase is that ```dp==0```, i.e., its children must have entered into phase in which the parent has just completed. In addition to this, parent also checks whether the next phase can be executed concurrently when the child is in the phase that's just completed by the parent, or whether the child has also completed the current phase. Together with the primary criterion, either of these two additional criteria is sufficient for the parent to enter into its next phase. For child to enter into the next phase, the following two must hold: Phase difference must be equal to one and the parent domain must have completed its phase. The inline ```phase_notify``` similarly skips if i.th routine does not correspond to a phase ending. Otherwise, it sets its phase completion flag to true.

```
inline phase_check(domain,i){
  if
  ::phaseBegins[i] ->
    if
    :: isParent() ->
       dp==0 && (phaseConcurrent[i] 
                   || domains[ichild].phaseCompleted) ->
       atomic{
         dp++;
         domain.phaseCompleted = false;
       }
    :: else ->
       dp>0  && domains[iparent].phaseCompleted ->
       atomic{
         dp--;
         domain.phaseCompleted = false;
       }
    fi
  :: else-> skip;
  fi
}

inline phase_notify(domain,i){
  if
  :: phaseBegins[(i+1)%NR] ->
        domain.phaseCompleted = true;
  :: else-> skip;
  fi
}
```

## Verification Approach

The correctness of the ASM approach depends not only on the progression of domains regulated by the phasing mechanism but also on the arrangement of the timestep routines as phases. While the phase execution criteria regulate the relative progressions of parent and child domains, the inclusion of routines in phases must be arranged in a way to ensure that no race conditions exists on the critical quantities. In our verification model, the phases are non-deterministically arranged in ```determinePhases()```, and, so all possible phase arrangements, i.e., the grouping of timestep routines into phases and the choices of whether the phases are concurrent, are checked exhaustively. Our aim, however, is to find the safe ones.

### vp1.pml:

Before determining the safe phase configurations, we first check a more general property: Regardless of how the timestep routines are grouped into phases, child domain should never copy an expired critical quantity. This is because the phasing criteria must prevent the child from overtaking its parent at all times. We check this property by defining the macro ```CHECK_SAFETY``` as follows:

```
#define CHECK_SAFETY assert(var>=0)
```

The assertion states that the variable representing a critical quantity to be copied should always be non-negative, i.e., a child domain should never overtake its parent. The output of the verification model indicates no errors for all possible phase arrangements.

### vp2.pml

The second property we check is that the child domain should never copy a critical quantity computed by the parent at a phase that is beyond the given phase difference threshold. To check this property, we update the macro ```CHECK\_SAFETY``` as follows and re-run the verification model:

```
#define CHECK_SAFETY assert(var<=threshold)
```

The output of the verification model indicates violations for this safety property. The execution trails leading to the erroneous states reveal that the reason for property violations is faulty phasing layouts where a parent can re-assign a critical property before it is copied by the child. To obtain a safe phase arrangement, one can manually modify the inline ```determinePhases()``` to eliminate the possibility of such phase arrangements that lead to a violation.

### vp3.pml

An alternative to this rather cumbersome approach is to let SPIN find safe phase arrangements automatically. In order to do this, we update the definition of the macro ```CHECK\_SAFETY``` so that a global boolean variable named ```safe```, initially set to ```true```, is assigned the outcome of the safety criterion evaluation.

```
bool safe = true;
#define CHECK_SAFETY safe=(var<=threshold)
```

Since the safety criterion ```var<=threshold``` states that a critical quantity should never be overriden by the parent before child copies it, we now give the parent process a higher priority to enforce a stress test. The effect of this modification in process priorities is that whenever the parent can override a critical quantity before the child copies its current value, it will.

```
run execute(iparent) priority 2;
run execute(ichild)  priority 1;
```

We then define a linear temporal logic (ltl) property ```notsafe``` stating that our safety criterion must eventually evaluate to ```false```. Since the model checker tries to find a counter-example for a given property, the existence of an error for this ltl property actually reveals the phase arrangements where the global variable ```safe``` is never set to false, i.e., where the system is always safe.

```
ltl notsafe {eventually !safe}
```

Using ```extractPhaseArrangements.py```, we extract the unique phase arrangements from the SPIN output. Considering the number of phases and the rate of concurrency, we pick the following phase arrangement:

\begin{lstlisting}
phaseBegins     = [1, 1, 1, 1, 1, 0]
phaseConcurrent = [1, 1, 1, 0, 1, 0]
\end{lstlisting}

```
Phase 0: Timestep initialization. (concurrent)
Phase 1: GWCE Assembly. (concurrent)
Phase 2: GWCE Solver. (concurrent)
Phase 3: Wet/Dry Algm - 1st half. (concurrent)
Phase 4: Wet/Dry Algm - 2st half and  Momentum Eqns Solver. (concurrent)
```

