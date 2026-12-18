#include "functions.h"
#include <iostream>
#include <fstream>
#include <vector>
#include <filesystem>
#include <string>
#include <sstream>
#include <algorithm>
#include <cctype>

using namespace std;

//detector characteristics
int time_per_degree = 3; // 3 minutes


// ---------------------------------------------------------------------------
// Extracts a specific field from a semicolon-separated line.
// position  – index of the field to extract (0-based)
// line_size – length of the input line
// line      – the full semicolon-delimited string
//
// The function scans the line character by character, counts semicolons,
// and collects characters belonging to the requested field.
// ---------------------------------------------------------------------------
string read_line(int position, int line_size, string line){
    string cell = "";
    int count = 0;
    for (int i = 0; i < line_size; i++) {
        char c = line[i];
        if (c == ';') {count++; continue;} // Count separators and skip them
        if (count == position) cell += c;  // If we reached the correct field, collect its characters
        else if (count > position) break;  // If we passed beyond the target field, stop reading
    }
    return cell;
}

// ---------------------------------------------------------------------------
// Reads a field from a semicolon-separated line and returns it as a string.
// This is essentially a direct wrapper around read_line().
// ---------------------------------------------------------------------------
string read_binary_string(int position, int line_size, string line)
{
    return read_line(position, line_size, line);
}

// ---------------------------------------------------------------------------
// Reads a single-bit value (0 or 1) from a semicolon-separated line.
// Extracts the field at the given position using read_line(),
// takes its first character, and converts it from char to integer.
// Example: '0' → 0, '1' → 1.
// ---------------------------------------------------------------------------
// Poprawka w istniejącym read_bit():
int read_bit(int position, int line_size, string line)
{
    string cell = read_line(position, line_size, line);
    if (cell.empty()) return -1;
    return cell[0] - '0';
}

// ---------------------------------------------------------------------------
// Reads a field from a semicolon-separated line and converts it to an integer.
// Internally uses read_line() and applies stoi() to the extracted substring.
// ---------------------------------------------------------------------------
int read_int(int position, int line_size, string line)
{
    return stoi(read_line(position, line_size, line)); //stoi - string to intiger
}

// ---------------------------------------------------------------------------
// A helper function for safely reading large numbers (e.g. time in ms)
// ---------------------------------------------------------------------------
long long read_long_long(int position, int line_size, string line) {
    string cell = read_line(position, line_size, line);
    if(cell.empty()) return 0;
    return stoll(cell);
}

// ---------------------------------------------------------------------------
// Manages with foldres in order to automatise the process
// folder  – indicates the places of folder
// The function checks whatever the designated folder have to be created
// or its already existing
// ---------------------------------------------------------------------------
void folder_managment(string folder){
    if (filesystem::exists(folder)) {
        if (filesystem::is_directory(folder)) {
            cout << "Folder '" << folder << "' already exist." << endl;
        } else {
            cout << "Error - name conflict: File '" << folder << "'exist, cannot make folder" << endl;
        }
        } else {
            // If the folder does not exist, attempt to create it and report success or failure.
            if (filesystem::create_directories(folder)) {
                cout << "Succesufully created folder: '" << folder << "'" << endl;
            } else {
                cout << "There was an error creating folder" << endl;
            }
        }
}

// ---------------------------------------------------------------------------
// time_to_angle()
// ---------------------------------------------------------------------------
// Reads a semicolon-separated data file where each line contains:
//   - a timestamp (position 0)
//   - coincidence for ex. '011111'
//   - a rotation direction bit (position 2): 0 or 1
//
// The function calculates an angle value for each line based on:
//
//   • rotation direction:
//        v3 = 0 → angle increases from   0 to 180 degrees
//        v3 = 1 → angle decreases from 180 to   0 degrees
//
//   • time difference between measurements:
//        every 180,000 ms (3 minutes) → angle changes by 1 degree
//
// If the direction bit changes between lines, the angle resets:
//        v3 = 0 → 0 degrees
//        v3 = 1 → 180 degrees
//
// The angle is appended to each line as a new semicolon-separated field,
// and the modified data is written back to the same file.
// ---------------------------------------------------------------------------
void time_to_angle(const string& file_angles)
{
    cout << "The time_to_angle() function has been activated." << endl;

    fstream data;
    data.open(file_angles, ios::in);

    if(data.good()){
        cout << "Access to the file " << file_angles << " has been granted!" << endl;

        vector<string> lines;
        string line;

        // --- Get first line ----
        getline(data, line);
        lines.push_back(line);

        // --- Get first value from the first line - initial time & rotation
        long long t0 = read_long_long(0, line.size(), line);        //initial time
        int v3_prev = read_bit(2, line.size(), line);               //rotation 0 or 1 determines direction

        // --- error time test ---
        long long t_err = read_long_long(0, line.size(), line);
        long long t1_err = read_long_long(0, line.size(), line);
        long long delta_t;
        long long t_prev = t0;

        int angle_inc = 1;     // for v3 = 1 - increasing to 180
        int angle_dec = 180;   // for v3 = 0 - decreasing to 0

        // --- Angle of the first line ---
        if (v3_prev == 1)
            lines[0] += ";" + to_string(angle_inc);
        else
            lines[0] += ";" + to_string(angle_dec);

        // ---- Get next lines ----
        while (getline(data, line)) {
            long long t1 = read_long_long(0, line.size(), line);
            long long dt = t1 - t0;
            int v3 = read_bit(2, line.size(), line);
            t1_err = t_prev;                         // --error time test ---

            // --- If the direction changes → reset the counter ---
            if (v3 != v3_prev) {
                angle_inc = 1;
                angle_dec = 180;
                delta_t = t1_err - t_err - 32400000LL; // --error time test ---
                t0 = t1;  // reference time reset
                t_err = t1;                          // --error time test ---
                //printf("%lld \n", delta_t);        // --error time test ---
                if (delta_t < -269071 || delta_t > -200293){
                    //printf("delta %lld \n", delta_t);
                    printf("error line - time: %lld \n", t0);
                }
            }

            // --- Update every 180,000 ms = 1 degree change---
            if (dt >= 180000) {
                t0 = t1 - dt + 180000;
                if (v3 == 1)
                    angle_inc++;
                else
                    angle_dec--;
            }

            // --- Adding an angle to the end of a line ---
            if (v3 == 1)
                line += ";" + to_string(angle_inc);
            else
                line += ";" + to_string(angle_dec);

            lines.push_back(line);

            v3_prev = v3; // remembering the direction for the next iteration
            t_prev = t1;                             // --error time test ---
        }

        data.close();
        cout << "The file " << file_angles <<" has been closed" << endl;

        // write vector to file
        ofstream out(file_angles, ios::trunc); //delete the old file -> print the values from vector
        for (auto& l : lines)
            out << l << "\n";
        out.close();

        cout << "Processing of the file " << file_angles <<" has been completed and safed." << endl;
    }
    else {
        cout << "Access to the file " << file_angles << " has been denied!" << endl;
    }
}

// ----------------------------------------------------------------------------
// time_per_angle()
// ------- --------------------------------------------------------------------
// This function reads an input file containing angle data and calculates the time spent at each angle. 
// It then writes the results to an output file, appending the calculated time for each angle to the 
// existing data in the output file.
// ----------------------------------------------------------------------------
void time_per_angle(string file_angles, string file_time_output) {
    cout << "time_per_angle() function has been activated." << endl;

    fstream data;
    data.open(file_angles, ios::in);

    if(data.good()){
        cout << "Acess to data has been granted!" << endl;

        string line;
        int angles[181] = {0};

        getline(data, line);
        int angle = read_int(3, line.size(), line);
        long long start_time = read_long_long(0, line.size(), line);
        angles[angle]++;

        while (getline(data, line)) {
            if (line.empty()) continue;
            if (read_int(3, line.size(), line) != angle) {
                long long current_time = read_long_long(0, line.size(), line);
                if (current_time - start_time < 60000)
                {
                    angles[angle]--;
                    angle = read_int(3, line.size(), line);
                    angles[angle]++;
                }
                else {
                angle = read_int(3, line.size(), line);
                angles[angle]++;
                }
                start_time = current_time;
            }
        }
        data.close();

        fstream file_in(file_time_output, ios::in);
        string old_lines[181];
        int rows = 0;
        while (getline(file_in, line)) {
            if (line.empty()) continue;
            old_lines[rows] = line;
            rows++;
        }
        file_in.close();

        fstream file(file_time_output, ios::out);
        for (int i = 0; i < rows; ++i) {
            int a = read_int(0, old_lines[i].size(), old_lines[i]);
            file << old_lines[i] << ";" << angles[a] * time_per_degree << endl;
        }

        file.close();
        cout << "Data has been saved successfully!" << endl;
    }
    else {
        cout << "Access to file was denided!" << endl;
    }
}

// ---------------------------------------------------------------------------
// deletes the lines where the angles are below 0 or above 180, which are not physical, 
//and then save the file with only those lines where angles are between 0 and 180
void delete_wrong_angles(string file_angles, string file_angles_processed){
    cout << "delete_wrong_angles() function has been activated." << endl;

    fstream data;
    data.open(file_angles, ios::in);

    if(data.good()){
        cout << "Access to the file " << file_angles << " has been granted!" << endl;

        vector<string> valid_lines;   // This will hold all lines that are valid and can be saved to the output file
        vector<string> current_block; // This is a temporary storage for lines belonging to the current block of data
                                      // with the same direction. We will only move these lines to valid_lines if the entire block is valid.

        int current_direction = -1;   // Flag for tracking the current direction (-1 at start)
        bool is_block_valid = true;   // We assume the new data block is valid until proven otherwise

        string line;
        while (getline(data, line)) {
            // Extract the direction and angle from the line
            int direction = read_bit(2, line.size(), line);
            int angle = read_int(3, line.size(), line);

            // Set the initial direction for the first line
            if (current_direction == -1) {
                current_direction = direction;
            }

            // Check if the direction has changed (e.g., from 1 to 0)
            if (direction != current_direction) {

                // Before we start processing the new block, we need to check if the previous block was valid.
                // If it was, we move all lines from current_block to valid_lines. If it wasn't, we discard the
                // entire block and print a message.
                if (is_block_valid) {
                    // If the block is valid, we add all lines from current_block to valid_lines
                    valid_lines.insert(valid_lines.end(), current_block.begin(), current_block.end());
                } else {
                    cout << "Deleted invalid block for direction: " << current_direction << endl;
                }

                // Now we can start processing the new block. We clear the current_block, update the current_direction,
                //and reset the is_block_valid flag for the new block.
                current_block.clear();          // Clear the current block for the new direction
                current_direction = direction;  // Update the current direction to the new one
                is_block_valid = true;          // Assume the new block is valid until we find an invalid angle in it
            }

            // Now we are processing a line that belongs to the current block. We add it to the current_block vector.
            // However, if the angle is invalid (below 0 or above 180), we mark the entire block as invalid by setting is_block_valid to false.
            // This means that when we encounter a direction change, we will discard all lines in this block instead of just the single invalid line.
            current_block.push_back(line);

            // Check if the angle is valid. If it's not, we mark the entire block as invalid. We will handle the actual discarding
            // of lines when we encounter a direction change or at the end of the file.
            if (angle < 0 || angle > 180) {
                is_block_valid = false;
            }
        }

        // After we finish reading the file, we need to check the last block of data. If it was valid, we add its lines to valid_lines.
        //If it wasn't, we discard it and print a message.
        if (!current_block.empty()) {
            if (is_block_valid) {
                valid_lines.insert(valid_lines.end(), current_block.begin(), current_block.end());
            } else {
                cout << "Deleted invalid block at the end of the file." << endl;
            }
        }

        data.close();
        cout << "The file " << file_angles <<" has been closed" << endl;

        // write vector to file
        ofstream out(file_angles_processed, ios::trunc); // delete the old file -> print the values from vector
        for (auto& l : valid_lines) {
            out << l << "\n";
        }
        out.close();

        cout << "Processing of the file " << file_angles_processed <<" has been completed and saved." << endl;
    }
    else {
        cout << "Access to the file " << file_angles << " has been denied!" << endl;
    }
}

// ---------------------------------------------------------------------------
// output_data()
// ---------------------------------------------------------------------------
// Reads a source text file (file_data), processes its lines, and writes
// selected semicolon-separated fields into a new output file (file_angles).
//
//   • Lines beginning with "Adafruit" or "Podłączenie karty SD" are skipped.
//   • For all other lines, the function extracts:
//         - field at position 1
//         - field at position 2
//         - field at position 13
//     using read_line(), and writes them to the output file in the format:
//         field1;field2;field13
// ---------------------------------------------------------------------------
void output_data(string file_data, string file_angles){
    fstream data;
    fstream file;
    data.open(file_data, ios::in);

    if(data.good()){
        cout << "Access to the file " << file_data << " has been granted!" << endl;
        string linia;
        
        file.open(file_angles, ios::out);
        cout << "Output file" << file_angles << " has been created." << endl;
        
        while (getline(data, linia)) {
            if (linia.rfind("Adafruit", 0) == 0) continue;
            if (linia.rfind("Podłączenie karty SD", 0) == 0) continue;
            if (linia.empty()) continue;
            else{
                file << read_line(1, linia.size(), linia) << ";";
                file << read_line(2, linia.size(), linia) << ";";                
                file << read_line(13, linia.size(), linia) << endl;
            }
        }
        file.close();
        cout << "Data saved successfully in "<< file_angles << endl;
    }
    else {
        cout << "Access to the file has been denied!" << endl;
    }
    data.close();
}

// ---------------------------------------------------------------------------
// save_to_file()
// ---------------------------------------------------------------------------
void save_to_file(string filepath, double time_array[], long long count_array[]) {
    ofstream out(filepath, ios::trunc);
    out << "Angle;Time_Minutes;Counts\n";
    for (int i = 0; i <= 180; ++i) {
        out << i << ";" << time_array[i] << ";" << count_array[i] << "\n";
    }
    out.close();
}

// ---------------------------------------------------------------------------
// vec_to_string()
// ---------------------------------------------------------------------------
// This function converts a vector of integers into a single string, with each integer separated by an underscore.
string vec_to_string(const vector<int>& v) {
    string s = "";
    for (size_t i = 0; i < v.size(); ++i) {
        s += to_string(v[i]);
        if (i != v.size() - 1) s += "_";
    }
    return s;
}

// ---------------------------------------------------------------------------
// match_coincidence()
// ---------------------------------------------------------------------------
// Checks whether a 6-bit coincidence string matches the requested category
// ("234f", "2", "3", "3f", "4", "3_4", "3_4f") or an exact bit pattern
// (e.g. "101111").
// ---------------------------------------------------------------------------
bool match_coincidence(const string& coin, const string& type){
    if (type == "234f") {
        return coin == "000000" || coin == "001011" || coin == "111000" ||
               coin == "010101" || coin == "100110" || coin == "101111" ||
               coin == "110111" || coin == "111011" || coin == "111101";
    }
    if (type == "2") {
        return coin == "101111" || coin == "110111" ||
               coin == "111011" || coin == "111101";
    }
    if (type == "3") {
        return coin == "001011" || coin == "111000";
    }
    if (type == "3f") {
        return coin == "001011" || coin == "111000" ||
               coin == "010101" || coin == "100110";
    }
    if (type == "4") {
        return coin == "000000";
    }
    if (type == "3_4") {
        return coin == "000000" || coin == "001011" || coin == "111000";
    }
    if (type == "3_4f") {
        return coin == "000000" || coin == "001011" || coin == "111000" ||
               coin == "010101" || coin == "100110";
    }
    return coin == type;
}

// ---------------------------------------------------------------------------
// coincidence()
// ---------------------------------------------------------------------------
// Reads an input file (time;coincidence;direction;angle), counts lines
// matching the requested coincidence type for each angle (0-180), writes
// angle;counts to file_coincidence, and appends time via time_per_angle().
// ---------------------------------------------------------------------------
void coincidence(string file_angles, string file_coincidence, string type){
    fstream data;
    data.open(file_angles, ios::in);

    if(data.good()){
        cout << "Access to data has been granted!" << endl;

        string line;
        fstream file(file_coincidence, ios::out);

        int angles[181] = {0};

        while (getline(data, line)) {
            if (line.empty()) continue;

            int angle = read_int(3, line.size(), line);
            string coin = read_line(1, line.size(), line);

            if (angle >= 0 && angle <= 180 && match_coincidence(coin, type)) {
                angles[angle]++;
            }
        }

        for (int i = 0; i <= 180; ++i) {
            file << i << ";" << angles[i] << endl;
        }

        file.close();
        data.close();
        time_per_angle(file_angles, file_coincidence);
        cout << "Data has been saved successfully!" << endl;
    }
    else {
        cout << "Access to file was denied!" << endl;
    }
}

// ---------------------------------------------------------------------------
// single_rotation_coincidence()
// ---------------------------------------------------------------------------
// Reads a processed angles file (time;coincidence;direction;angle), splits it
// into single-rotation angle files whenever the direction bit changes, and
// calls coincidence() for the requested type on each rotation.
// ---------------------------------------------------------------------------
void single_rotation_coincidence(string file_angles, string output_folder, string type){
    fstream data;
    data.open(file_angles, ios::in);

    if(data.good()){
        cout << "Access to data has been granted!" << endl;

        while (output_folder.size() > 1 && output_folder.back() == '/') {
            output_folder.pop_back();
        }
        folder_managment(output_folder);

        string label = filesystem::path(output_folder).filename().string();

        string line;
        int angles[181] = {0};
        int time_counts[181] = {0};
        int current_direction = -1;
        int current_angle = -1;
        long long start_time = 0;
        int rotation_counter = 1;

        while (getline(data, line)) {
            if (line.empty()) continue;

            int direction = read_bit(2, line.size(), line);
            if (direction == -1) continue;

            long long current_time = read_long_long(0, line.size(), line);
            string coin = read_line(1, line.size(), line);
            int angle = read_int(3, line.size(), line);

            if (current_direction == -1) {
                current_direction = direction;
                current_angle = angle;
                start_time = current_time;
                if (angle >= 0 && angle <= 180) {
                    time_counts[angle]++;
                }
            }
            else if (direction != current_direction) {
                string rot_output_file = output_folder + "/rot_" + to_string(rotation_counter) + "_" + label + ".txt";
                fstream file(rot_output_file, ios::out);
                for (int a = 0; a <= 180; ++a) {
                    file << a << ";" << angles[a] << ";" << time_counts[a] * time_per_degree << endl;
                    angles[a] = 0;
                    time_counts[a] = 0;
                }
                file.close();

                rotation_counter++;
                current_direction = direction;
                current_angle = angle;
                start_time = current_time;
                if (angle >= 0 && angle <= 180) {
                    time_counts[angle]++;
                }
            }
            else if (angle != current_angle) {
                if (current_time - start_time < 60000) {
                    if (current_angle >= 0 && current_angle <= 180) {
                        time_counts[current_angle]--;
                    }
                }
                current_angle = angle;
                if (current_angle >= 0 && current_angle <= 180) {
                    time_counts[current_angle]++;
                }
                start_time = current_time;
            }

            if (angle >= 0 && angle <= 180 && match_coincidence(coin, type)) {
                angles[angle]++;
            }
        }

        if (current_direction != -1) {
            string rot_output_file = output_folder + "/rot_" + to_string(rotation_counter) + "_" + label + ".txt";
            fstream file(rot_output_file, ios::out);
            for (int a = 0; a <= 180; ++a) {
                file << a << ";" << angles[a] << ";" << time_counts[a] * time_per_degree << endl;
            }
            file.close();
        }

        data.close();
        cout << "Data has been saved successfully!" << endl;
    }
    else {
        cout << "Access to file was denied!" << endl;
    }
}

// ---------------------------------------------------------------------------
// parse_ranges()
// ---------------------------------------------------------------------------
vector<int> parse_ranges(const string& input){
    vector<int> result;
    stringstream ss(input);
    string token;

    while (getline(ss, token, ',')) {
        token.erase(remove_if(token.begin(), token.end(), [](unsigned char c){ return isspace(c); }), token.end());
        if (token.empty()) continue;

        size_t dash_pos = token.find('-');
        if (dash_pos != string::npos) {
            int start = stoi(token.substr(0, dash_pos));
            int end = stoi(token.substr(dash_pos + 1));
            for (int i = start; i <= end; ++i) {
                result.push_back(i);
            }
        } else {
            result.push_back(stoi(token));
        }
    }
    return result;
}

// ---------------------------------------------------------------------------
// get_safe_filename()
// ---------------------------------------------------------------------------
string get_safe_filename(string input){
    input.erase(remove_if(input.begin(), input.end(), [](unsigned char c){ return isspace(c); }), input.end());
    replace(input.begin(), input.end(), ',', '_');
    return input;
}

// ---------------------------------------------------------------------------
// sum_files()
// ---------------------------------------------------------------------------
void sum_files(vector<string> input_files, string output_file){
    long long total_counts[181] = {0};
    long long total_time[181] = {0};
    int loaded_files = 0;

    for (const string& input_file : input_files) {
        fstream data;
        data.open(input_file, ios::in);

        if(data.good()){
            cout << "Access to file " << input_file << " has been granted!" << endl;
            loaded_files++;

            string line;
            while (getline(data, line)) {
                if (line.empty()) continue;

                int angle = read_int(0, line.size(), line);
                long long counts = read_long_long(1, line.size(), line);
                long long time_min = read_long_long(2, line.size(), line);

                if (angle >= 0 && angle <= 180) {
                    total_counts[angle] += counts;
                    total_time[angle] += time_min;
                }
            }

            data.close();
        }
        else {
            cout << "Access to file " << input_file << " was denied! Skipping." << endl;
        }
    }

    if (loaded_files == 0) {
        cout << "No input files were loaded for " << output_file << endl;
        return;
    }

    string parent_dir = filesystem::path(output_file).parent_path().string();
    if (!parent_dir.empty()) {
        folder_managment(parent_dir);
    }

    fstream file(output_file, ios::out);
    for (int a = 0; a <= 180; ++a) {
        file << a << ";" << total_counts[a] << ";" << total_time[a] << endl;
    }
    file.close();
    cout << "Data saved successfully in " << output_file << endl;
}

void sum_files(string file1, string file2, string output_file){
    sum_files(vector<string>{file1, file2}, output_file);
}

// ---------------------------------------------------------------------------
// aggregate_coincidence()
// ---------------------------------------------------------------------------
void aggregate_coincidence(vector<int> target_series, string input_base_dir, string file_coincidence, string suffix){
    vector<string> input_files;
    for (int series_id : target_series) {
        input_files.push_back(input_base_dir + "/dane_" + to_string(series_id) + "/processed/coin_" + to_string(series_id) + suffix);
    }
    sum_files(input_files, file_coincidence);
}

void aggregate_coincidence(vector<int> target_series, string single_series_dir, string selected_series_dir){
    if (target_series.empty()) {
        cout << "No series specified." << endl;
        return;
    }

    string target_dir =  selected_series_dir + "/series_" + vec_to_string(target_series);
    string output_path = target_dir + "/coin";

    folder_managment(target_dir);

    aggregate_coincidence(target_series, single_series_dir, output_path + "_2.txt",    "_2.txt");
    aggregate_coincidence(target_series, single_series_dir, output_path + "_3.txt",    "_3.txt");
    aggregate_coincidence(target_series, single_series_dir, output_path + "_4.txt",    "_4.txt");
    aggregate_coincidence(target_series, single_series_dir, output_path + "_3_4.txt",  "_3_4.txt");
    aggregate_coincidence(target_series, single_series_dir, output_path + "_3f.txt",   "_3f.txt");
    aggregate_coincidence(target_series, single_series_dir, output_path + "_4f.txt",   "_4.txt");
    aggregate_coincidence(target_series, single_series_dir, output_path + "_3_4f.txt", "_3_4f.txt");
    aggregate_coincidence(target_series, single_series_dir, output_path + "_234f.txt", "_234f.txt");
}

// ---------------------------------------------------------------------------
// aggregate_rotations()
// ---------------------------------------------------------------------------
void aggregate_rotations(int series_id, string rotations_str, string input_base_dir, string file_coincidence, string label){
    vector<int> rotations = parse_ranges(rotations_str);
    vector<string> input_files;

    string folder_label = "rot_" + to_string(series_id) + "_" + label;

    for (int rot : rotations) {
        input_files.push_back(input_base_dir + "/" + to_string(series_id) + "_series/" + folder_label + "/rot_" + to_string(rot) + "_" + folder_label + ".txt");
    }

    sum_files(input_files, file_coincidence);
}

void aggregate_rotations(int series_id, string rotations_str, string single_rotation_dir, string selected_rotations_dir){
    string target_dir =  selected_rotations_dir + "/rotations_" + to_string(series_id) + "_" + get_safe_filename(rotations_str);
    string output_path = target_dir + "/coin";

    folder_managment(target_dir);

    aggregate_rotations(series_id, rotations_str, single_rotation_dir, output_path + "_2.txt",    "2");
    aggregate_rotations(series_id, rotations_str, single_rotation_dir, output_path + "_3.txt",    "3");
    aggregate_rotations(series_id, rotations_str, single_rotation_dir, output_path + "_4.txt",    "4");
    aggregate_rotations(series_id, rotations_str, single_rotation_dir, output_path + "_3_4.txt",  "3_4");
    aggregate_rotations(series_id, rotations_str, single_rotation_dir, output_path + "_3f.txt",   "3f");
    aggregate_rotations(series_id, rotations_str, single_rotation_dir, output_path + "_4f.txt",   "4");
    aggregate_rotations(series_id, rotations_str, single_rotation_dir, output_path + "_3_4f.txt", "3_4f");
    aggregate_rotations(series_id, rotations_str, single_rotation_dir, output_path + "_234f.txt", "234f");
}