#include <cstdint>
#include <vector>
#include "THnSparse.h"

// Generic single-pass 1D projector: all selections and target axes are passed from Python.
void fast_proj(
    const THnSparse* sparse,
    // 1. Global box selections (applied to all outputs), like low/high centrality
    int n_global_sels, const int* global_axes, const int* global_lo, const int* global_hi,
    // 2. Scenario bitmasks (e.g., side x mean-pT windows), flattened with per-axis offsets
    int n_scens, int n_scen_axes, const int* scen_axes, const int* scen_offsets, const uint64_t* scen_masks,
    // 3. Cutset bitmasks (e.g., 41 BDT cutsets), flattened with per-axis offsets
    int n_cuts, int n_cut_axes, const int* cut_axes, const int* cut_offsets, const uint64_t* cut_masks,
    // 4. Per-scenario variable-length 1D projection target axes & flat output buffers (allocated in Python)
    int n_batch_hists, const int* scen_hist_start, const int* proj_axes, const int64_t* hist_offsets,
    double* out_val, double* out_err2
) {
    const int ndim = sparse->GetNdimensions();
    std::vector<int> coord(ndim);
    const uint64_t all_scens = (n_scens == 64) ? ~uint64_t(0) : ((uint64_t(1) << n_scens) - 1);
    const uint64_t all_cuts = (n_cuts == 64) ? ~uint64_t(0) : ((uint64_t(1) << n_cuts) - 1);
    const bool has_err = sparse->GetCalculateErrors(); // check if the THnSparse has weighted errors enabled sumW2()
    const Long64_t n_bins = sparse->GetNbins();

    for (Long64_t i = 0; i < n_bins; ++i) {
        const double val = sparse->GetBinContent(i, coord.data());
        // Skip empty bins
        if (val == 0.0) continue;

        // apply global selections
        bool pass = true;
        for (int j = 0; j < n_global_sels; ++j) {
            const int b = coord[global_axes[j]];
            if (b < global_lo[j] || b > global_hi[j]) { pass = false; break; }
        }
        if (!pass) continue;

        // apply scenario masks for different scenarios (e.g., side x mean-pT windows)
        uint64_t s_mask = all_scens;
        for (int j = 0; j < n_scen_axes; ++j) {
            s_mask &= scen_masks[scen_offsets[j] + coord[scen_axes[j]]];
            if (!s_mask) break;
        }
        if (!s_mask) continue;

        // apply cutset masks for different final outputs (e.g., 41 BDT cutsets) proj_xx.root
        uint64_t c_mask = all_cuts;
        for (int j = 0; j < n_cut_axes; ++j) {
            c_mask &= cut_masks[cut_offsets[j] + coord[cut_axes[j]]];
            if (!c_mask) break;
        }
        if (!c_mask) continue;

        // if not weighted errors, use the bin content as the error squared (Poisson statistics)
        const double err2 = has_err ? sparse->GetBinError2(i) : val;
        while (s_mask) {
            // Count Trailing Zeros, find the lowest set bit for the scenario
            const int scen = __builtin_ctzll(s_mask); // hitted scenario index
            // Clear the lowest set bit
            s_mask &= s_mask - 1;

            // Histogram index slice [h_beg, h_end) for this scenario
            const int h_beg = scen_hist_start[scen];
            const int h_end = scen_hist_start[scen + 1];

            // Apply the cutset masks
            uint64_t cm = c_mask;
            while (cm) {
                // Count Trailing Zeros, find the lowest set bit for the cutset
                const int cut = __builtin_ctzll(cm); // hitted cutset index
                // Clear the lowest set bit
                cm &= cm - 1;

                const int64_t cut_base = static_cast<int64_t>(cut) * n_batch_hists;
                for (int h = h_beg; h < h_end; ++h) {
                    const int b = coord[proj_axes[h]];
                    const int64_t idx = hist_offsets[cut_base + h] + b;
                    out_val[idx] += val;
                    out_err2[idx] += err2;
                }
            }
        }
    }
}