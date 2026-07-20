#include <iostream>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <random>
#include <cmath>
#include "cityh.h"
using namespace std;

mt19937 rng(random_device{}());

int binomial(int n, double p) {
    if (n <= 0) return 0;
    p = max(0.0, min(1.0, p));
    binomial_distribution<int> dist(n, p);
    return dist(rng);
}

void printStats(vector<city>& cities) {
    long long totalS = 0, totalI = 0, totalR = 0, totalD = 0, totalV = 0;

    for (auto& c : cities) {
        totalS += c.getS();
        totalI += c.getI();
        totalR += c.getR();
        totalD += c.getD();
        totalV += c.getV();
    }

    long long totalPop = totalS + totalI + totalR + totalD + totalV;

    cout << "\nGLOBAL STATS\n";
    cout << "Total Population: " << totalPop << endl;
    cout << "Susceptible: " << totalS << endl;
    cout << "Infected: " << totalI << endl;
    cout << "Recovered: " << totalR << endl;
    cout << "Deaths: " << totalD << endl;
    cout << "Vaccinated: " << totalV << endl;

    cout << "Infection %: " << (100.0 * totalI / totalPop) << "%\n";
    cout << "Death %: " << (100.0 * totalD / totalPop) << "%\n";

    cout << "\n\n";
}

void printMenu(vector<city>& cities, vector<int>& initCityList, bool &start, bool &exit) {
    cout << "1. View list of all the cities" << endl;
    cout << "2. View cities added to initial breakout list" << endl;
    cout << "3. Add cities of initial breakout" << endl;
    cout << "4. Remove cities from initial breakout list" << endl;
    cout << "5. Change City Configurations" << endl;
    cout << "6. Start Simulation" << endl;
    cout << "7. Exit Program" << endl;

    unordered_map<int, string> SnoToCity = getCityFromSno();

    int n;
    cin >> n;

    switch(n) {
        case 1: {
            int sz = cities.size();
            for(int i = 0; i < sz; i++) cout << i << ". " << cities[i].getName() << endl;
            break;
        }

        case 2: {
            if(initCityList.empty()) cout << "No cities added yet" << endl;

            else {
                for(int it : initCityList) {
                    cout << it << ". " << SnoToCity[it] << endl;
                }
            }

            break;
        }
            
        case 3: {
            int input = -2;

            cout << "[It is recommended to view the list of all cities before entering cities]" << endl;

            while(true) {
                cout << "Enter city number (0-308) (-1 to stop): ";
                cin >> input;

                if(input == -1) break;
                
                if(input >= 0 && input <= 308) {
                    if(find(initCityList.begin(), initCityList.end(), input) != initCityList.end()) cout << "City already added" << endl;
                    else {
                        initCityList.push_back(input);
                        cities[input].initCity();
                    }
                }

                else cout << "Invalid city number. Please refer to city list." << endl;
            }

            break;
        }

        case 4: {
            if(initCityList.empty()) {
                cout << "No cities added yet!" << endl;
                break;
            }

            int input = -2;

            while(!initCityList.empty()) {
                cout << "Enter city number to remove from initial breakout list  (-1 to quit): ";
                cin >> input;

                if(input == -1) break;

                auto it = find(initCityList.begin(), initCityList.end(), input);

                if(it != initCityList.end()) initCityList.erase(it);
                else cout << "No such city found!" << endl;
            }

            break;
        }

        case 5: {
            changeCityConf(cities);
            break;
        }

        case 6: {
            if(initCityList.empty()) cout << "Atleast one initial city required!" << endl;
            else {
                printStats(cities);
                start = true;
                return;
            }
            break;
        }   

        case 7: {
            exit = true;
            return;
            break;
        }

        default: {
            cout << "Invalid input. Please try again." << endl;
            break;
        }
    }
}

void advanceDay(vector<city>& cities, double& travel_rate) {
    int n = cities.size();

    vector<vector<pair<int,int>>> graph = LoadEdges();

    vector<int> oldS(n), oldI(n), pop(n);

    for (int i = 0; i < n; i++) {
        oldS[i] = cities[i].getS();
        oldI[i] = cities[i].getI();
        pop[i]  = cities[i].getPopulation();
    }

    vector<int> dS(n, 0), dI(n, 0), dR(n, 0), dD(n, 0), dV(n, 0);
    vector<int> incoming(n, 0);

    // WITHIN CITY
    for (int i = 0; i < n; i++) {

        if (oldI[i] == 0) continue;

        double beta = cities[i].getBeta();
        double gamma = cities[i].getGamma();
        double deathRate = cities[i].getDeathRate();
        double vaccRate = cities[i].getVaccRate();

        // infection probability
        double p = 1.0 - exp(-beta * oldI[i] / (double)pop[i]);

        int new_inf = binomial(oldS[i], p);

        int remainingS = oldS[i] - new_inf;

        int vacc = binomial(remainingS, vaccRate);

        int rec = binomial(oldI[i], gamma);

        int remainingI = oldI[i] - rec;

        int deaths = binomial(remainingI, deathRate);

        dS[i] -= (new_inf + vacc);
        dI[i] += (new_inf - rec - deaths);
        dR[i] += rec;
        dD[i] += deaths;
        dV[i] += vacc;
    }

    // INTERCITY SPREAD
    for (int u = 0; u < n; u++) {
        if (oldI[u] == 0) continue;

        int travelers = binomial(pop[u], travel_rate);

        if (travelers == 0) continue;

        int infected_travelers = binomial(travelers, oldI[u] / (double)pop[u]);
                                          
        if (infected_travelers == 0) continue;

        auto& nbrs = graph[u];
        int deg = nbrs.size();
        if (deg == 0) continue;

        int per = infected_travelers / deg;

        for (auto& [v, w] : nbrs) {
            incoming[v] += per;
        }
    }

    for (int i = 0; i < n; i++) {

        int inf_in = incoming[i];

        dS[i] -= inf_in;
        dI[i] += inf_in;

        cities[i].applyDelta(dS[i], dI[i], dR[i], dD[i], dV[i]);
    }
}

string classify(double val, double minv, double maxv) {
    double step = (maxv - minv) / 5.0;

    if (val < minv + step) return "Very Low";
    else if (val < minv + 2*step) return "Low";
    else if (val < minv + 3*step) return "Medium";
    else if (val < minv + 4*step) return "High";
    else return "Very High";
}

void printCityStats(vector<city>& cities) {
    int n;
    cout << "Enter city number (0-308): ";
    cin >> n;

    if (n < 0 || n >= cities.size()) {
        cout << "Invalid city number\n";
        return;
    }

    city& c = cities[n];

    cout << "\nCITY STATS\n";
    cout << "City: " << c.getName() << endl;

    cout << "Susceptible: " << c.getS() << endl;
    cout << "Infected: " << c.getI() << endl;
    cout << "Recovered: " << c.getR() << endl;
    cout << "Deaths: " << c.getD() << endl;
    cout << "Vaccinated: " << c.getV() << endl;

    int total = c.getS() + c.getI() + c.getR() + c.getD();

    cout << "Infection %: " << (100.0 * c.getI() / total) << "%\n";
    cout << "Death %: " << (100.0 * c.getD() / total) << "%\n";

    cout << "\n--- PARAMETERS ---\n";

    cout << "Beta (Infection Rate): " << c.getBeta() << " (" << classify(c.getBeta(), 0.1, 0.6) << ")\n";

    cout << "Gamma (Recovery Rate): " << c.getGamma() << " (" << classify(c.getGamma(), 0.05, 0.3) << ")\n";

    cout << "Death Rate: " << c.getDeathRate() << " (" << classify(c.getDeathRate(), 0.0005, 0.01) << ")\n";

    cout << "Vaccination Rate: " << c.getVaccRate() << " (" << classify(c.getVaccRate(), 0.001, 0.02) << ")\n";

    cout << "\n\n";
}

void imposeLockdown(vector<city>& cities, double& travel_rate) {

    int choice;
    cout << "1. City Lockdown\n";
    cout << "2. Nationwide Lockdown\n";
    cout << "Enter choice: ";
    cin >> choice;

    if (choice == 1) {
        int n;
        cout << "Enter city number (0-308): ";
        cin >> n;

        if (n < 0 || n > 308) {
            cout << "Invalid city number\n";
            return;
        }

        cities[n].LDCity();
    }

    else if (choice == 2) {
        int severity;
        cout << "Enter lockdown severity (0-100): ";
        cin >> severity;

        if (severity < 0 || severity > 100) {
            cout << "Invalid severity\n";
            return;
        }

        for (auto& c : cities) {
            c.setLockdown(severity);
        }

        travel_rate = 0.002 - 0.000019 * severity;

        cout << "Nationwide lockdown applied.\n";
    }

    else {
        cout << "Invalid choice\n";
    }
}

void removeLockdown(vector<city>& cities, double& travel_rate) {
    for (auto& c : cities) {
        c.setLockdown(0);
    }

    travel_rate = 0.002;

    cout << "All lockdowns removed.\n";
}

void viewImportantCities(vector<city>& cities) {
    int n = cities.size();

    vector<vector<pair<int,int>>> graph = LoadEdges();

    vector<pair<int,double>> infectedList;  // (city, ratio)
    vector<pair<int,double>> riskList;      // (city, density*pop)
    vector<pair<int,int>> degreeList;       // (city, degree)

    for (int i = 0; i < n; i++) {
        double pop = cities[i].getPopulation();
        double I = cities[i].getI();

        double ratio = I / pop;
        infectedList.push_back({i, ratio});

        double risk = cities[i].getDensity() * pop;
        riskList.push_back({i, risk});

        degreeList.push_back({i, graph[i].size()});
    }

    sort(infectedList.begin(), infectedList.end(), [](auto& a, auto& b) { return a.second > b.second; });

    sort(riskList.begin(), riskList.end(), [](auto& a, auto& b) { return a.second > b.second; });

    sort(degreeList.begin(), degreeList.end(), [](auto& a, auto& b) { return a.second > b.second; });

    cout << "\nIMPORTANT CITIES\n";

    cout << "\n[Top Infected Cities]\n";
    for (int i = 0; i < 5; i++) {
        int idx = infectedList[i].first;
        cout << idx << ". " << cities[idx].getName() << " (Infection %: " << infectedList[i].second * 100 << "%)\n";
    }

    cout << "\n[High Risk Cities (Dense + Populous)]\n";
    for (int i = 0; i < 5; i++) {
        int idx = riskList[i].first;
        cout << idx << ". " << cities[idx].getName() << "\n";
    }

    cout << "\n[Highly Connected Cities (Hubs)]\n";
    for (int i = 0; i < 5; i++) {
        int idx = degreeList[i].first;
        cout << idx << ". " << cities[idx].getName() << " (Connections: " << degreeList[i].second << ")\n";
    }

    cout << "\n[Critical Overlap (Infected + Hub)]\n";
    for (int i = 0; i < 10; i++) {
        int idx = infectedList[i].first;

        if (graph[idx].size() > degreeList[n/5].second) cout << idx << ". " << cities[idx].getName() << "\n";
    }

    cout << "\n\n";
}

void viewRecommendedStrategies(vector<city>& cities) {
    int n = cities.size();

    cout << "\nRECOMMENDED LOCKDOWN STRATEGY\n";

    long long totalI = 0, totalPop = 0;

    for (auto& c : cities) {
        totalI += c.getI();
        totalPop += c.getPopulation();
    }

    double infectionRate = (double)totalI / totalPop;

    cout << "Current Infection %: " << infectionRate * 100 << "%\n";

    vector<pair<int,double>> infectedList;

    for (int i = 0; i < n; i++) {
        double pop = cities[i].getPopulation();
        double ratio = cities[i].getI() / pop;
        infectedList.push_back({i, ratio});
    }

    sort(infectedList.begin(), infectedList.end(), [](auto& a, auto& b) { return a.second > b.second; });

    vector<int> hotspots;
    for (int i = 0; i < min(5, n); i++) hotspots.push_back(infectedList[i].first);


    if (infectionRate < 0.0005) {
        cout << "\n[Strategy]\n";
        cout << "Infection is very low.\n";
        cout << " No lockdown needed\n";
        cout << " Monitor situation\n";
    }

    else if (infectionRate < 0.002) {
        cout << "\n[Strategy: Targeted Lockdown]\n";
        cout << "Lockdown only in high-infection cities:\n";

        for (int idx : hotspots) {
            cout << idx << ". " << cities[idx].getName() << "\n";
        }

        cout << "Severity: Moderate\n";
        cout << "Duration: 5 to 7 days\n";
    }

    else if (infectionRate < 0.01) {
        cout << "\n[Strategy: Hybrid Lockdown]\n";

        cout << "1. Strong lockdown in hotspots:\n";
        for (int idx : hotspots) {
            cout << idx << ". " << cities[idx].getName() << "\n";
        }

        cout << "\n2. Mild restrictions nationwide\n";
        cout << "Duration: 7 to 10 days\n";
    }

    else {
        cout << "\n[Strategy: Nationwide Lockdown]\n";
        cout << "Infection is widespread.\n";
        cout << "→ Apply strong nationwide lockdown\n";
        cout << "→ Duration: 10 to 14 days\n";
    }

    cout << "\n\n";
}

void simulation(vector<city>& cities, vector<int>& initCityList, bool& end) {
    cout << "1. Change City Configurations" << endl;
    cout << "2. Advance by 1 day" << endl;
    cout << "3. Advance by multiple days" << endl;
    cout << "4. Impose Lockdown" << endl;
    cout << "5. Remove Lockdown" << endl;
    cout << "6. View city-wise statistics" << endl;
    cout << "7. View important cities" << endl;
    cout << "8. View recommended lockdown strategies" << endl;
    cout << "9. End simulation" << endl;

    int n;
    cin >> n;

    double travel_rate = 0.002;

    switch(n) {
        case 1: {
            changeCityConf(cities);
            break;
        }
            
        case 2: {
            advanceDay(cities, travel_rate);
            printStats(cities);
            break;
        }

        case 3: {
            int ch;

            cout << "Input number of days to advance simulation(2-100): ";
            cin >> ch;

            if(ch >= 2 && ch <= 100) {
                for(int i = 0; i < ch; i++) advanceDay(cities, travel_rate);
                printStats(cities);
            }

            else cout << "Invalid input" << endl;

            break;
        }

        case 4: {
            imposeLockdown(cities, travel_rate);
            break;
        }

        case 5: {
            removeLockdown(cities, travel_rate);
            break;
        }

        case 6: {
            printCityStats(cities);
            break;
        }

        case 7: {
            viewImportantCities(cities);
            break;
        }

        case 8: {
            viewRecommendedStrategies(cities);
            break;
        }

        case 9: {
            end = true;
            return;
            break;
        }

        default: {
            cout << "Invalid input" << endl;
            break;
        }
    }
}

int main() {
    vector<city> cities = LoadCities();

    bool exit = false, start = false, end = false;

    vector<int> initCities;

    cout << "Pandemic Spread Simulation and Containment Analysis System" << endl << endl;
    while(true) {
        printMenu(cities, initCities, start, exit);
        if(exit || start) break;
    }

    if(exit) return -1;

    while(true) {
        simulation(cities, initCities, end);
        if(end) break;
    }
    
    return 0;
}