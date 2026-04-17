//Code for: The evolution of a condition-dependent mutation rate enhances evolvability
//Code written by: Timo J.B. van Eldijk and Jana M. Riederer
//This file contains the code for the simulation of a condition-dependent mutation rate.


#include <iostream>
#include <random>
#include <vector>
#include <fstream>
#include <cstdlib>
#include <cmath>
#include <chrono>
#include <string>
#include <iomanip>
#include <utility>
#include <chrono>

int maxtime;
int saveinterval;
int popsize;
std::string couple; //value yes or no, indicating self-referent or not self-referent mutation rates
std::string selstrString;
std::string startmutAString;
std::string startmutBString;
double mutmutrate;
double mutmuteffect;
double envmuteffect;
std::string envchangeintervalString; 
std::string startswitchpointString; 
int seed;
int StartSeed;
int EndSeed;


//Reading in parameters from file
void readParameters(const std::string& parFileName)
{
    std::ifstream ifs(parFileName.c_str());
    if (!ifs.is_open()) { std::cerr << "Unable to open parfile " << parFileName << '\n'; exit(EXIT_FAILURE); }
    for (;;) {
        std::string parId;
        ifs >> parId;
        if (ifs.good()) {
            if (parId == "maxtime") { ifs >> maxtime; }
            else if (parId == "saveinterval") { ifs >> saveinterval; }
            else if (parId == "popsize") { ifs >> popsize; }
            else if (parId == "couple") { ifs >> couple; }
            else if (parId == "selstr") { ifs >> selstrString; }
            else if (parId == "startmutA") { ifs >> startmutAString; }
            else if (parId == "startmutB") { ifs >> startmutBString; }
            else if (parId == "mutmutrate") { ifs >> mutmutrate; }
            else if (parId == "mutmuteffect") { ifs >> mutmuteffect; }
            else if (parId == "envmuteffect") { ifs >> envmuteffect; }
            else if (parId == "envchangeinterval") { ifs >> envchangeintervalString; }
            else if (parId == "startswitchpoints") { ifs >> startswitchpointString; }
            else if (parId == "StartSeed") { ifs >> StartSeed; }
            else if (parId == "EndSeed") { ifs >> EndSeed; }
            else { std::cerr << "unknown parname in file"; exit(EXIT_FAILURE); }
        }
        else break;
    }
}

class Individual {
public:
    void set_mutA(double);
    double get_mutA();
    void set_mutB(double);
    double get_mutB();
    void set_switchpoint(double);
    double get_switchpoint();
    void set_envtrait(double);
    double get_envtrait();
    double mismatch;
    double fitness;
private:
    double mutA;
    double mutB;
    double switchpoint;
    double envtrait;
};


void Individual::set_mutA(double MutA) {
    mutA = MutA;
};
void Individual::set_mutB(double MutB) {
    mutB = MutB;
};
void Individual::set_switchpoint(double SwitchPoint) {
    switchpoint = SwitchPoint;
};
void Individual::set_envtrait(double EnvTrait) {
    envtrait = EnvTrait;
};

double Individual::get_mutA() {
    return mutA;
};
double Individual::get_mutB() {
    return mutB;
};
double Individual::get_switchpoint() {
    return switchpoint;
};
double Individual::get_envtrait() {
    return envtrait;
};

//splits a string "str" each time the token appears
std::vector<std::string> split(std::string str, std::string token) {
    std::vector<std::string> result;
    while (str.size()) {
        int index = str.find(token);
        if (index != std::string::npos) {
            result.push_back(str.substr(0, index));
            str = str.substr(index + token.size());
            if (str.size() == 0)result.push_back(str);
        }
        else {
            result.push_back(str);
            str = "";
        }
    }
    return result;
}

//Initializing the population
std::vector<Individual> Initialize(int Popsize, double startmutA, double startmutB, double startswitchpoint) {
    std::vector<Individual> Population;
    for (int i = 0; i < Popsize; i++) {
        Individual NewIndividual;
        NewIndividual.set_mutA(startmutA);
        NewIndividual.set_mutB(startmutB);
        NewIndividual.set_switchpoint(startswitchpoint);
        NewIndividual.set_envtrait(0.5);
        Population.push_back(NewIndividual);
    }
    return Population;
}

//Take the population and calculate some average values
std::vector<double> Summarise_population(std::vector<Individual> Population) {

    double mutrateA_sum = 0;
    double mutrateB_sum = 0;
    double envtrait_sum = 0;
    double switchpoint_sum = 0;
    double mismatch_sum = 0;
    double fitness_sum = 0;

    for (int i = 0; i < Population.size(); ++i) {
        envtrait_sum += Population[i].get_envtrait();
        mutrateA_sum += Population[i].get_mutA();
        mutrateB_sum += Population[i].get_mutB();
        switchpoint_sum += Population[i].get_switchpoint();
        mismatch_sum += Population[i].mismatch;
        fitness_sum += Population[i].fitness;
    }
    double average_envtrait = envtrait_sum / static_cast <double> (Population.size());
    double average_mutrateA = mutrateA_sum / static_cast <double> (Population.size());
    double average_mutrateB = mutrateB_sum / static_cast <double> (Population.size());
    double average_switchpoint = switchpoint_sum / static_cast <double> (Population.size());
    double average_mismatch = mismatch_sum / static_cast <double> (Population.size());
    double average_fitness = fitness_sum / static_cast <double> (Population.size());

    std::vector<double> summary{ average_mutrateA, average_mutrateB, average_switchpoint,
        average_envtrait, average_mismatch, average_fitness };

    return summary;
}

int main(int argc, char* argv[])
{
    const auto starttime = std::chrono::system_clock::now();
    std::string parameterFileName = "parameters_plastic.txt"; //read in the corresponding parameter file - modify the file title to get different settings
    readParameters(parameterFileName);
    std::mt19937_64 rng; //create rng

    std::cout << "maxtime: " << maxtime << '\n'
        << "seed: " << seed << '\n'
        << "saveinterval: " << saveinterval << '\n'
        << "popsize: " << popsize << '\n'
        << "couple: " << couple << '\n'
        << "selstr: " << selstrString << '\n'
        << "startmutA: " << startmutAString << '\n'
        << "startmutB: " << startmutBString << '\n'
        << "mutmutrate: " << mutmutrate << '\n'
        << "mutmuteffect: " << mutmuteffect << '\n'
        << "envmuteffect: " << envmuteffect << '\n'
        << "envchangeinterval " << envchangeintervalString << '\n'
        << "startswitchpoints " << startswitchpointString << std::endl;

    // make a vector of environmental change speeds
    std::vector<std::string> envchangevectorString = split(envchangeintervalString, ",");
    std::vector<double> envchangevector;
    for (int i = 0; i < envchangevectorString.size(); i++) {
        double nextValue = std::stod(envchangevectorString[i]);
        envchangevector.push_back(nextValue);
    }    
    //make a vector of initial values for the switchpoint (aka, the threshold)
    std::vector<std::string> StartSwitchpoint_vectorString = split(startswitchpointString, ",");
    std::vector<double> StartSwitchpoints;
    for (int i = 0; i < StartSwitchpoint_vectorString.size(); i++) {
        double nextValue = std::stod(StartSwitchpoint_vectorString[i]);
        StartSwitchpoints.push_back(nextValue);
    }
    //make a vector of initial values for mutation rate A
    std::vector<std::string> MutA_vectorString = split(startmutAString, ",");
    std::vector<double> MutA_Start;
    for (int i = 0; i < MutA_vectorString.size(); i++) {
        double nextValue = std::stod(MutA_vectorString[i]);
        MutA_Start.push_back(nextValue);
    }
    //make a vector of initial values for mutation rate B
    std::vector<std::string> MutB_vectorString = split(startmutBString, ",");
    std::vector<double> MutB_Start;
    for (int i = 0; i < MutB_vectorString.size(); i++) {
        double nextValue = std::stod(MutB_vectorString[i]);
        MutB_Start.push_back(nextValue);
    }
    //make a vector of selection strengths
    std::vector<std::string> SelStr_vectorString = split(selstrString, ",");
    std::vector<double> selstrvec;
    for (int i = 0; i < SelStr_vectorString.size(); i++) {
        double nextValue = std::stod(SelStr_vectorString[i]);
        selstrvec.push_back(nextValue);
    }
    //make a vector with the values of coupled Yes/No
    std::vector<std::string> couplevector = split(couple, ",");

    //Output file stream
    std::ofstream ofs1("FileOutput.csv"); //Here, add a file name of your choice

    ofs1 << "Time" << "," << "Average_MutrateA" << "," << "Average_MutrateB" << "," << "Average_Switchpoint" << "," << "Average_Envtrait" << "," 
        << "Env_Value" << "," << "Seed" << "," << "AvgMismatch" << "," << "AvgFitness" << "," << "AvgMismatchCumulative" << ","
        << "EnvChangeSpeed" << "," << "InitMutA" << "," << "InitMutB" << "," << "InitThresh" << "," << "Couple";
    ofs1 << '\n';

    for (int seed = StartSeed; seed < EndSeed; seed++) {
        rng.seed(seed);//set seed
        std::cout << "Seed: " << seed << std::endl;

        for (int selstr_nr = 0; selstr_nr != selstrvec.size(); selstr_nr++) {
            for (int mutA_nr = 0; mutA_nr != MutA_Start.size(); mutA_nr++) {
                for (int mutB_nr = 0; mutB_nr != MutB_Start.size(); mutB_nr++) {
                    for (int couple_nr = 0; couple_nr != couplevector.size(); couple_nr++) {
                        for (int env_nr = 0; env_nr != envchangevector.size(); env_nr++) {
                            for (int switch_nr = 0; switch_nr != StartSwitchpoints.size(); switch_nr++) {

                                //Initialize the population
                                std::vector<Individual> Population = Initialize(popsize, MutA_Start[mutA_nr], MutB_Start[mutB_nr], StartSwitchpoints[switch_nr]);

                                //Distribution from which the environment is drawn
                                std::uniform_real_distribution<double> uniform(0.0, 1.0);

                                //Distribution from which mutations are drawn
                                std::normal_distribution<double>normalenv(0.0, envmuteffect);
                                std::normal_distribution<double>normalmut(0.0, mutmuteffect);

                                //Initialize the environment
                                double currentenv = uniform(rng);
                                int timetochange = maxtime + 1; //so it will never change in the loop...
                                if (envchangevector[env_nr] != 0) { //unless the environment is variable
                                    std::geometric_distribution<int>geometric(1 / envchangevector[env_nr]); 
                                    timetochange = geometric(rng); 
                                }
                                int switchcounter = 0;

                                //Print the current parameters & time since start to the console
                                const auto p1 = std::chrono::system_clock::now();
                                std::cout << "Time: " << std::chrono::duration_cast<std::chrono::seconds>(p1.time_since_epoch()).count() - std::chrono::duration_cast<std::chrono::seconds>(starttime.time_since_epoch()).count() <<
                                    " Seed " << seed << ", Envchange " << envchangevector[env_nr] << ", Couple " << couplevector[couple_nr] << ", Switchpoint " << StartSwitchpoints[switch_nr] << std::endl;

                                //Some variables to keep track of the cumulative mismatch
                                double Mismatch_Sum = 0;
                                double Mismatch_Denominator = 0;
                                double Mismatch_SoFar = 0;

                                for (int time = 0; time <= maxtime; time++) { //looping through time

                                    //Check if the environment needs changing
                                    if (switchcounter == timetochange && envchangevector[env_nr] != 0) {
                                        currentenv = uniform(rng);
                                        std::geometric_distribution<int>geometric(1 / envchangevector[env_nr]);
                                        timetochange = geometric(rng);
                                        switchcounter = -1;
                                    }
                                    //Advance the counter
                                    switchcounter = switchcounter + 1;

                                    //Calculate fitness
                                    std::vector<double>fitnessvec;
                                    for (int i = 0; i < Population.size(); i++) {
                                        double indivfit = std::exp(-(selstrvec[selstr_nr]) * std::pow((currentenv - Population[i].get_envtrait()), 2.0));
                                        fitnessvec.push_back(indivfit);
                                        Population[i].fitness = indivfit;
                                        Population[i].mismatch = std::abs((currentenv - Population[i].get_envtrait()));
                                    }

                                    //Calculate the cumulative mismatch
                                    if (time >= 190000) {
                                        for (int i = 0; i < Population.size(); i++) {
                                            Mismatch_Sum = Mismatch_Sum + Population[i].mismatch;
                                        }
                                        Mismatch_Denominator = Mismatch_Denominator + static_cast <double> (Population.size());
                                        Mismatch_SoFar = Mismatch_Sum / static_cast <double> (Mismatch_Denominator);
                                    }

                                    //Save the data
                                    if (time != 0) {
                                        if (time % saveinterval == 0) {
                                            std::vector<double> summary = Summarise_population(Population);
                                            ofs1 << time << "," << summary[0] << "," << summary[1] << "," << summary[2] << "," << summary[3] << "," 
                                                << currentenv << "," << seed << "," << summary[4] << "," << summary[5] << "," << Mismatch_SoFar << ","
                                                << envchangevector[env_nr] << "," << MutA_Start[mutA_nr] << "," << MutB_Start[mutB_nr] << "," 
                                                << StartSwitchpoints[switch_nr] << "," << couplevector[couple_nr] << '\n';
                                        }
                                    }

                                    //Draw who will reproduce
                                    std::vector<int> repvec; //vector that contains positions of reproducing individuals
                                    std::discrete_distribution<int> weightedLottery(fitnessvec.begin(), fitnessvec.end());
                                    for (int i = 0; i < popsize; ++i) {
                                        repvec.push_back(weightedLottery(rng));
                                    }

                                    //Make an empty vector of individuals, this will be the new population
                                    std::vector<Individual> NewPop;

                                    //Add new individuals, with mutation
                                    for (int i = 0; i < repvec.size(); i++) {

                                        double currentmutationrate;
                                        if (fitnessvec[repvec[i]] >= (1 - Population[repvec[i]].get_switchpoint())) {
                                            currentmutationrate = Population[repvec[i]].get_mutA();
                                        }
                                        if (fitnessvec[repvec[i]] < (1 - Population[repvec[i]].get_switchpoint())) {
                                            currentmutationrate = Population[repvec[i]].get_mutB();
                                        }

                                        double currentmutmutationrate; //This is the mutation rate with which the mutation rate mutates
                                        if (couplevector[couple_nr] == "no") { currentmutmutationrate = mutmutrate; } //If "couple=no", use a fixed mutationrate (i.e., not self-referent)
                                        if (couplevector[couple_nr] == "yes") { currentmutmutationrate = currentmutationrate; } //If "couple=yes", use the mutationrate of this individual (i.e., self-referent)

                                        std::bernoulli_distribution mutmutation(currentmutmutationrate);
                                        std::bernoulli_distribution envmutation(currentmutationrate);

                                        Individual NewIndividual;

                                        //The new individual inherits some traits
                                        if (envmutation(rng)) {
                                            double mutatedenv = Population[repvec[i]].get_envtrait() + normalenv(rng);
                                            while (mutatedenv < 0 || mutatedenv > 1) {
                                                mutatedenv = Population[repvec[i]].get_envtrait() + normalenv(rng);
                                            }
                                            NewIndividual.set_envtrait(mutatedenv);
                                        }
                                        else {
                                            NewIndividual.set_envtrait(Population[repvec[i]].get_envtrait());
                                        }

                                        if (mutmutation(rng)) {
                                            double mutatedmutA = Population[repvec[i]].get_mutA() + normalmut(rng);
                                            while (mutatedmutA <= 0 || mutatedmutA >= 1) {
                                                mutatedmutA = Population[repvec[i]].get_mutA() + normalmut(rng);
                                            }
                                            NewIndividual.set_mutA(mutatedmutA);
                                        }
                                        else {
                                            NewIndividual.set_mutA(Population[repvec[i]].get_mutA());
                                        }

                                        if (mutmutation(rng)) {
                                            double mutatedmutB = Population[repvec[i]].get_mutB() + normalmut(rng);
                                            while (mutatedmutB <= 0 || mutatedmutB >= 1) {
                                                mutatedmutB = Population[repvec[i]].get_mutB() + normalmut(rng);
                                            }
                                            NewIndividual.set_mutB(mutatedmutB);
                                        }
                                        else {
                                            NewIndividual.set_mutB(Population[repvec[i]].get_mutB());
                                        }

                                        if (mutmutation(rng)) {
                                            double mutatedswitchpoint = Population[repvec[i]].get_switchpoint() + normalmut(rng);
                                            while (mutatedswitchpoint <= -0.1 || mutatedswitchpoint >= 1.1) {
                                                mutatedswitchpoint = Population[repvec[i]].get_switchpoint() + normalmut(rng);
                                            }
                                            NewIndividual.set_switchpoint(mutatedswitchpoint);
                                        }
                                        else {
                                            NewIndividual.set_switchpoint(Population[repvec[i]].get_switchpoint());
                                        }

                                        //Add the new individual to the offspring population
                                        NewPop.push_back(NewIndividual);

                                    }
                                    //Update the population
                                    Population = NewPop;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}