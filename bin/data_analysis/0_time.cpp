// This function will calculate working time of detector
// Principle:
// Detector is rotating from 0 till 180 - changing 1 degree per 3 minutes
// Last digit in data set inform which direction detector was moving
// We calculate how many times detector changed direction as int count
// To calculate wokrin time W = 3 minutes x 180 x count
// We expect detectors to work for at least hours, so the final result
// should be in hours.

#include <iostream>
#include <fstream>
#include <string>
#include "functions.h"

using namespace std;

int main() {
    const int START = 1;   // from which data file to start
    const int END   = 11;   // where to finish

    for (int i = START; i <= END; ++i) {
        string data_file = "/home/kacper/MuonDensityMapping/bin/data_analysis/input/dane_" + to_string(i) + ".log";
        cout << "--- Series " << i << " ---" << endl;

        fstream data;
        data.open(data_file, ios::in);

        if (data.good()) {
            string line;
            int current_direction = -1;
            int rot_count = 0;

            while (getline(data, line)) {
                if (line.empty() || line == "\r") continue;
                if (line.rfind("Adafruit", 0) == 0) continue;
                if (line.rfind("Pod", 0) == 0) continue;

                int dir = read_bit(13, line.size(), line);
                if (dir != 0 && dir != 1) continue;

                if (current_direction == -1) {
                    current_direction = dir;
                    rot_count = 1;
                }
                else if (dir != current_direction) {
                    current_direction = dir;
                    rot_count++;
                }
            }
            data.close();

            if (rot_count == 0) {
                cout << "No valid data in file." << endl;
            }
            else {
                // 3 minutes (180 s) * 180 degrees = 32400 s (9 h) per rotation
                long long working_time_sec = 180LL * 180LL * rot_count;

                if (working_time_sec > 86400) {
                    long long days = working_time_sec / 86400;
                    long long hours = (working_time_sec - (days * 86400)) / 3600;
                    cout << "Detector was working aprox. " << days << " days " << hours << "h (" << rot_count << " rotations)" << endl;
                }
                else {
                    cout << "Detector was working aprox. " << working_time_sec / 3600 << "h (" << rot_count << " rotations)" << endl;
                }
            }
        }
        else {
            cout << "Access to the file " << data_file << " has been denied!" << endl;
        }
    }

    return 0;
}