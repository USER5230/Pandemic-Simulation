#ifndef CITYH_H
#define CITYH_H

#include <iostream>
#include <vector>
#include <unordered_map>
#include <utility>
#include "rapidcsv.h"

#define base_beta 0.3
#define base_gamma 0.1
#define base_deathRate 0.005
#define base_vaccRate 0.0001
#define densityRef 6000

class city {
    std::string name;
    int population;
    double density, hdi;

    double density_norm, beta, gamma, deathRate, vaccRate, policyFactor, ldConst;

    int S, I, R, D, V;

    void computeParams() {
        policyFactor = 1 - 0.3 * hdi;
        density_norm = density / (density + densityRef);
        beta = base_beta * (1 + 0.6 * density_norm) * (1 - 0.3 * hdi) * policyFactor * ldConst;
        gamma = base_gamma * (0.7 + 0.6 * hdi);
        deathRate = base_deathRate * (0.5 - 0.4 * hdi);
        vaccRate = base_vaccRate * (0.5 + hdi);        
    }

public:
    city(){}

    city(std::string n, int p, double d, double h) {
        name = n;
        population = p;
        density = d;
        hdi = h;
        S = population;
        I = 0;
        R = 0;
        D = 0;
        V = 0;
        ldConst = 1;

        computeParams();
    }

    double getBeta() const { return beta; }
    double getGamma() const { return gamma; }
    double getDeathRate() const { return deathRate; }
    double getVaccRate() const { return vaccRate; }
    int getS() const { return S; }
    int getI() const { return I; }
    int getR() const { return R; }
    int getD() const { return D; }
    int getV() const { return V; }
    int getPopulation() const { return population; }
    double getDensity() const { return density; }
    std::string getName() const { return name; }

    void applyDelta(int dS, int dI, int dR, int dD, int dV) {
        S += dS;
        I += dI;
        R += dR;
        D += dD;
        V += dV;
    }

    void setLockdown(int severity) {
        if (severity < 0 || severity > 100) return;

        ldConst = 1 - 0.007 * severity;
        computeParams();
    }

    void LDCity() {
        int in;
        std::cout << "Enter lockdown severity(0-100): ";
        std::cin >> in;

        if(in >= 0 && in <= 100) {
            ldConst = 1 - 0.007 * in;
            computeParams();
        }
        else std::cout << "Invalid input" << std::endl;
    }

    void initCity() {
        int n;
        std::cout << "Enter number of people initially infected: (" << static_cast<int>(0.00001 * population) << " - " << static_cast<int>(0.01 * population) << "): ";
        std::cin >> n;

        if(n >= static_cast<int>(0.00001 * population) && n <= static_cast<int>(0.01 * population)) {
            I = n;
            S = population - I;
        }
        else std::cout << "Invalid number" << std::endl;
    }

    void changebeta() {
        int x;
        std::cout << "Enter new infection rate from 0 to 100 (low to high): ";
        std::cin >> x;

        if(x >= 0 && x <= 100) {
            beta = 0.005 * x + 0.1;
        }
        else std::cout << "Invalid value" << std::endl;
    }

    void changegamma() {
        int x;
        std::cout << "Enter new recovery rate from 0 to 100 (low to high): ";
        std::cin >> x;    
        
        if(x >= 0 && x <= 100) {
            gamma = 0.0025 * x + 0.05;
        }
        else std::cout << "Invalid value" << std::endl;
    }

    void changedeathrate() {
        int x;
        std::cout << "Enter new death rate from 0 to 100 (low to high): ";
        std::cin >> x;      
        
        if(x >= 0 && x <= 100) {
            deathRate = 0.000095 * x + 0.0005;
        }
        else std::cout << "Invalid value" << std::endl;
    }

    void changevaccrate() {
        int x;
        std::cout << "Enter new vaccination rate from 0 to 100 (low to high): ";
        std::cin >> x;    
        
        if(x >= 0 && x <= 100) {
            vaccRate = 0.000009 * x + 0.00001;
        }
        else std::cout << "Invalid value" << std::endl;
    }

    void changepolfac() {
        int x;
        std::cout << "Enter new policy effectiveness from 0 to 100 (low to high): ";
        std::cin >> x;   
        
        if(x >= 0 && x <= 100) {
            policyFactor = 0.005 * x + 0.5;
        }
        else std::cout << "Invalid value" << std::endl;
    }
};

void changeCityConf(std::vector<city>& cities) {
    int n;
    std::cout << "Enter city number: ";
    std::cin >> n;

    if(n < 0 || n > 308) {
        std::cout << "Invalid city number." << std::endl;
        return;
    }

    while(true) {
        int c;
        std::cout << "Choose paramater to modify" << std::endl;
        std::cout << "Enter 1 to change infection rate" << std::endl;
        std::cout << "Enter 2 to change recovery rate" << std::endl;
        std::cout << "Enter 3 to change death rate" << std::endl;
        std::cout << "Enter 4 to change vaccination rate" << std::endl;
        std::cout << "Enter 5 to change policy factor" << std::endl;
        std::cout << "Enter 6 to exit and save changes" << std::endl;
        std::cin >> c;

        switch(c) {
            case 1:
                cities[n].changebeta();
                break;

            case 2:
                cities[n].changegamma();
                break;

            case 3:
                cities[n].changedeathrate();
                break;

            case 4:
                cities[n].changevaccrate();
                break;

            case 5:
                cities[n].changepolfac();
                break;

            case 6:
                return;
                break;

            default:
                std::cout << "Invalid choice" << std::endl;
                break;
        }
    }
}

std::vector<city> LoadCities() {
    rapidcsv::Document citylist("info.csv");

    int n = citylist.GetRowCount();

    std::vector<std::string> names = citylist.GetColumn<std::string>(1);
    std::vector<int> pops = citylist.GetColumn<int>(3);
    std::vector<double> dens = citylist.GetColumn<double>(4);
    std::vector<double> hdi = citylist.GetColumn<double>(5);

    std::vector<city> cities(n); 

    for(int i = 0; i < n; i++) {
        cities[i] = city(names[i], pops[i], dens[i], hdi[i]);
    }

    return cities;
}

std::unordered_map<std::string, int> getSnoOfCity() {
    rapidcsv::Document citylist("info.csv");

    int n = citylist.GetRowCount();

    std::vector<std::string> cts = citylist.GetColumn<std::string>(1);

    std::unordered_map<std::string, int> um;

    for(int i = 0; i < n; i++) {
        um[cts[i]] = i;
    }

    return um;
}

std::unordered_map<int, std::string> getCityFromSno() {
    rapidcsv::Document citylist("info.csv");

    int n = citylist.GetRowCount();

    std::vector<std::string> cts = citylist.GetColumn<std::string>(1);

    std::unordered_map<int, std::string> um;

    for(int i = 0; i < n; i++) {
        um[i] = cts[i];
    }

    return um;
}

std::vector<std::vector<std::pair<int, int>>> LoadEdges() {
    rapidcsv::Document edgelist("city_graph.csv");
    rapidcsv::Document cts("info.csv");

    std::vector<std::string> origins = edgelist.GetColumn<std::string>(0);
    std::vector<std::string> dest = edgelist.GetColumn<std::string>(1);
    std::vector<int> weights = edgelist.GetColumn<int>(2);

    int n = cts.GetRowCount(), size = edgelist.GetRowCount();

    std::unordered_map<std::string, int> cityToSno = getSnoOfCity();

    std::vector<std::vector<std::pair<int, int>>> ans(n);

    for(int i = 0; i < size; i++) {
        int origin_sno = cityToSno[origins[i]];
        int dest_sno = cityToSno[dest[i]];

        ans[origin_sno].push_back({dest_sno, weights[i]});
    }

    return ans;
}

#endif