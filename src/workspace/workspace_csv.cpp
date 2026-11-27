// =============================================================================
//  ADCS-1 :: src/workspace/workspace_csv.cpp
// -----------------------------------------------------------------------------
//  CSV drop-in for the MATLAB workspace (format: docs/workspace.md).
//  One file per variable, <name>.csv, laid out exactly like MATLAB's
//      writematrix(X, 'X.csv')
//  i.e. plain numbers, comma separated, no header, MATLAB rows = file lines.
//  The 3-D Area array is stored as  writematrix(reshape(Area,18,[]),'Area.csv')
//  (18 x N: row 3*(f-1)+i holds Area(i,f,:)).
// =============================================================================
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "adcs/workspace.hpp"

namespace adcs {

using ml::Mat;

void write_matrix_csv(const std::string& path, const Mat& M) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("write_matrix_csv: cannot open " + path);
    f << std::setprecision(17);
    for (std::size_t r = 1; r <= M.rows(); ++r) {
        for (std::size_t c = 1; c <= M.cols(); ++c) f << (c > 1 ? "," : "") << M(r, c);
        f << "\n";
    }
}

Mat read_matrix_csv(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("read_matrix_csv: cannot open " + path);
    std::vector<std::vector<double>> rows;
    std::string line;
    while (std::getline(f, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.find_first_not_of(" \t") == std::string::npos) continue;  // skip blank lines
        std::vector<double> row;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, ',')) {
            std::size_t pos = 0;
            double v = 0;
            try {
                v = std::stod(cell, &pos);  // accepts NaN / Inf like readmatrix
            } catch (const std::exception&) {
                throw std::runtime_error("read_matrix_csv: non-numeric cell '" + cell + "' in " + path +
                                         " (no header lines allowed)");
            }
            if (cell.find_first_not_of(" \t", pos) != std::string::npos)
                throw std::runtime_error("read_matrix_csv: bad cell '" + cell + "' in " + path);
            row.push_back(v);
        }
        if (!rows.empty() && row.size() != rows.front().size())
            throw std::runtime_error("read_matrix_csv: ragged rows in " + path);
        rows.push_back(std::move(row));
    }
    if (rows.empty()) throw std::runtime_error("read_matrix_csv: empty file " + path);
    Mat M(rows.size(), rows.front().size());
    for (std::size_t r = 0; r < rows.size(); ++r)
        for (std::size_t c = 0; c < rows[r].size(); ++c) M.at0(r, c) = rows[r][c];
    return M;
}

void save_workspace_csv(const Workspace& ws, const std::string& dir) {
    std::filesystem::create_directories(dir);
    auto p = [&](const char* name) { return (std::filesystem::path(dir) / (std::string(name) + ".csv")).string(); };
    write_matrix_csv(p("Magnetic_Field_ECI"), ws.Magnetic_Field_ECI);
    write_matrix_csv(p("Sun_Intensity_Satellite"), ws.Sun_Intensity_Satellite);
    write_matrix_csv(p("Magnetic_Field_Body"), ws.Magnetic_Field_Body);
    write_matrix_csv(p("Sun_Intensity_Body"), ws.Sun_Intensity_Body);
    write_matrix_csv(p("Area_Body"), ws.Area_Body);
    write_matrix_csv(p("Ang_Vel_Satellite"), ws.Ang_Vel_Satellite);
    // reshape(Area,18,[])
    Mat A18(18, ws.Area.dim3());
    for (std::size_t k = 1; k <= ws.Area.dim3(); ++k)
        for (std::size_t f = 1; f <= 6; ++f)
            for (std::size_t i = 1; i <= 3; ++i) A18(3 * (f - 1) + i, k) = ws.Area(i, f, k);
    write_matrix_csv(p("Area"), A18);
    if (!ws.Quaternion_True.empty()) write_matrix_csv(p("Quaternion_True"), ws.Quaternion_True);
    if (!ws.Position_ECI.empty()) write_matrix_csv(p("Position_ECI"), ws.Position_ECI);
}

Workspace load_workspace_csv(const std::string& dir) {
    namespace fs = std::filesystem;
    auto p = [&](const char* name) { return (fs::path(dir) / (std::string(name) + ".csv")).string(); };
    auto need = [&](const char* name, std::size_t rows) {
        Mat M = read_matrix_csv(p(name));
        if (M.rows() != rows)
            throw std::runtime_error(std::string("load_workspace_csv: ") + name + ".csv has " +
                                     std::to_string(M.rows()) + " rows, expected " + std::to_string(rows) +
                                     " (one MATLAB row per line, e.g. writematrix(" + name + ",'" + name +
                                     ".csv'))");
        return M;
    };
    Workspace ws;
    ws.Magnetic_Field_ECI = need("Magnetic_Field_ECI", 3);
    ws.Sun_Intensity_Satellite = need("Sun_Intensity_Satellite", 3);
    ws.Magnetic_Field_Body = need("Magnetic_Field_Body", 3);
    ws.Sun_Intensity_Body = need("Sun_Intensity_Body", 3);
    ws.Ang_Vel_Satellite = need("Ang_Vel_Satellite", 3);
    ws.Area_Body = need("Area_Body", 3);
    if (ws.Area_Body.cols() != 6) throw std::runtime_error("load_workspace_csv: Area_Body.csv must be 3x6");
    Mat A18 = need("Area", 18);
    ws.Area = Array3(3, 6, A18.cols());
    for (std::size_t k = 1; k <= A18.cols(); ++k)
        for (std::size_t f = 1; f <= 6; ++f)
            for (std::size_t i = 1; i <= 3; ++i) ws.Area(i, f, k) = A18(3 * (f - 1) + i, k);
    if (fs::exists(p("Quaternion_True"))) ws.Quaternion_True = need("Quaternion_True", 4);
    if (fs::exists(p("Position_ECI"))) ws.Position_ECI = need("Position_ECI", 3);

    // N = the shortest per-sample variable (what can be indexed safely).
    std::size_t N = ws.Magnetic_Field_ECI.cols();
    for (std::size_t c : {ws.Sun_Intensity_Satellite.cols(), ws.Magnetic_Field_Body.cols(),
                          ws.Sun_Intensity_Body.cols(), ws.Ang_Vel_Satellite.cols(), A18.cols()})
        N = std::min(N, c);
    ws.N = N;
    ws.dt = 1.0;
    ws.source = "csv:" + dir;
    return ws;
}

Workspace load_or_generate_workspace(const std::string& csv_dir) {
    if (!csv_dir.empty()) return load_workspace_csv(csv_dir);
    return generate_workspace();
}

}  // namespace adcs
