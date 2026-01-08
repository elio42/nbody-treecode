#include <iostream>
#include <cmath>
#include <fstream>
#include <cstdlib>
#include <bits/stdc++.h>
#include <cfenv>
using namespace std;

float get_softening(int N, float masses[], float x[], float y[], float z[]){
    float dist[N];
    float r1_2, hmv, v_particle;

    for (int i = 0; i < N; i++){
        dist[i] = sqrt(x[i]*x[i] + y[i]*y[i] + z[i]*z[i]);
    }
    sort(dist, dist + N);

    r1_2 = dist[int(N / 2)];
    hmv = (4/3) * M_PI * pow(r1_2, 3);
    v_particle = hmv / (N/2);
    //Will overestimate the mean interparticle separation
    return cbrt(v_particle);
}

int main(int argc, char *argv[]){
    feenableexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
    const float G = 1., softining_multiplier = 0.001;
    
    string filename = "../data/data.ascii";
    if (argc >= 2){
        filename = argv[1];
    }

    ifstream f_in(filename);
    if (!f_in.is_open()) {
        cerr << "Error opening the file!";
        return 1;
    }
    string s;

    char del = ' ';
    getline(f_in, s, del);
    cout << s.substr(1) << endl;
    int N = stoi(s.substr(1));
    getline(f_in, s);

    float masses[N];
    float x[N];
    float y[N];
    float z[N];
    float vx[N];
    float vy[N];
    float vz[N];
    float softening[N];
    float potential[N];

    for (int i = 0; i < N; i++){
        if (!getline(f_in, s)){
            exit(1);
        }
        masses[i] = stof(s);
    }
    for (int i = 0; i < N; i++){
        if (!getline(f_in, s)){
            exit(1);
        }
        x[i] = stof(s);
    }
    for (int i = 0; i < N; i++){
        if (!getline(f_in, s)){
            exit(1);
        }
        y[i] = stof(s);
    }
    for (int i = 0; i < N; i++){
        if (!getline(f_in, s)){
            exit(1);
        }
        z[i] = stof(s);
    }
    for (int i = 0; i < N; i++){
        if (!getline(f_in, s)){
            exit(1);
        }
        vx[i] = stof(s);
    }
    for (int i = 0; i < N; i++){
        if (!getline(f_in, s)){
            exit(1);
        }
        vy[i] = stof(s);
    }
    for (int i = 0; i < N; i++){
        if (!getline(f_in, s)){
            exit(1);
        }
        vz[i] = stof(s);
    }
    for (int i = 0; i < N; i++){
        if (!getline(f_in, s)){
            exit(1);
        }
        softening[i] = stof(s);
    }
    for (int i = 0; i < N; i++){
        if (!getline(f_in, s)){
            exit(1);
        }
        potential[i] = stof(s);
    }
    f_in.close();

    float dist, force_ij, temp, soft_param;
    float forces[N][3];
    memset(forces, 0, N * 3 * sizeof(forces[0][0]));

    soft_param = get_softening(N, masses, x, y, z) * softining_multiplier;
    cout << "soft_param: " << soft_param << endl;

    ofstream f_out("forces.txt");

    for (int i = 0; i < N; i++){
        if (i % 1000 == 0){
            cout << i << endl;
        }
        for (int j = 0; j < N; j++){
            if (i == j){
                continue;
            }
            dist = sqrt(pow(x[i] - x[j], 2) + pow(y[i] - y[j], 2) + pow(z[i] - z[j], 2));
            force_ij = (G * masses[i] * masses[j]) / (pow(dist, 2) + soft_param);
            temp = sqrt((x[i]-x[j])*(x[i]-x[j]) + (y[i]-y[j])*(y[i]-y[j]) + (z[i]-z[j])*(z[i]-z[j]));

            if (((x[i]-x[j]) / temp) > 1 || ((y[i]-y[j]) / temp) > 1 || ((z[i]-z[j]) / temp) > 1){
                exit(99);
            }

            forces[i][0] += force_ij * ((x[i]-x[j]) / temp);
            forces[i][1] += force_ij * ((y[i]-y[j]) / temp);
            forces[i][2] += force_ij * ((z[i]-z[j]) / temp);
        }
        f_out << x[i] << "\t" << y[i] << "\t" << z[i] << "\t";
        f_out << forces[i][0] << "\t";
        f_out << forces[i][1] << "\t";
        f_out << forces[i][2] << endl;
    }
    f_out.close();
    return 0;
}