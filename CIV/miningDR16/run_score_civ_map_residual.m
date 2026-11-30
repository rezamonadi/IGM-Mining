% RUN_SCORE_CIV_MAP_RESIDUAL
% Score each MAP doublet fit once, using pixel-noise-normalized residuals.
% Each processed chunk is loaded once. Candidate spectra are read once into
% memory before scoring starts, so scoring never pauses for spectrum-file I/O.

clearvars -except ans
clc
run_timer = tic;
total_candidate_time = 0;
total_fit_time = 0;
total_preload_time = 0;
num_candidates_processed = 0;

project_directory = fileparts(mfilename('fullpath'));
cd(project_directory);

% -------- Settings you may want to change --------
processed_dir = fullfile(project_directory,'data','dr16','processed');
p_civ_cut = 0.85;                 % Score candidates with p(CIV) strictly above this.
line_half_window_kms = 500;       % Doublet line region around either transition.
outer_half_window_kms = 1500;      % Includes blue/red pixels around the lines.
model_buffer_kms = 250;            % Extra pixels for stable profile convolution edges.
other_candidate_mask_kms = 250;   % Hide other doublet-winning components locally.
% -----------------------------------------------

output_dir = fullfile(processed_dir,'map_doublet_residual_inspection');
if ~isfolder(output_dir)
    mkdir(output_dir);
end

batch_files = dir(fullfile(processed_dir, ...
    'processed_qsos_tst_REW_fine_doublet_only_S_*_E_*.mat'));
assert(~isempty(batch_files), ...
    'No doublet-only processed batches found in %s.',processed_dir);
assert(exist('voigt_iP_transition','file') == 3, ...
    'Compile voigt_iP_transition before running this MAP-profile scorer.');

% Read the filtered-test to catalog-row mapping and order chunks numerically.
filter_data = load(fullfile(processed_dir,'filter_flags.mat'),'filter_flags');
eligible_parent_rows = find(filter_data.filter_flags == 0);
chunk_ranges = nan(numel(batch_files),2);
for batch_ind = 1:numel(batch_files)
    token = regexp(batch_files(batch_ind).name, ...
        '_S_(\d+)_E_(\d+)\.mat$','tokens','once');
    assert(~isempty(token),'Cannot parse row range from %s.',batch_files(batch_ind).name);
    chunk_ranges(batch_ind,:) = [str2double(token{1}),str2double(token{2})];
end
[~,order] = sort(chunk_ranges(:,1));
batch_files = batch_files(order);
chunk_ranges = chunk_ranges(order,:);

% Score every filtered-test row represented by the processed chunks found
% above. Keep gaps out of the selection; absent chunks are not inferred.
assert(all(chunk_ranges(:,1)>=1 & chunk_ranges(:,2)>=chunk_ranges(:,1)) && ...
    all(chunk_ranges(:,2)<=numel(eligible_parent_rows)), ...
    'A processed chunk range is outside the filtered-test row mapping.');
assert(all(chunk_ranges(2:end,1)>chunk_ranges(1:end-1,2)), ...
    'Processed chunk row ranges overlap or are not in ascending order.');
chunk_test_rows = arrayfun(@(k) (chunk_ranges(k,1):chunk_ranges(k,2))', ...
    (1:size(chunk_ranges,1))','UniformOutput',false);
selected_test_rows = vertcat(chunk_test_rows{:});

% Use a fresh run directory so reruns preserve all earlier score files.
run_id = char(datetime('now','Format','yyyyMMdd_HHmmss'));
run_output_dir = fullfile(output_dir,['run_' run_id]);
assert(~isfolder(run_output_dir), ...
    'Output directory already exists; refusing to overwrite: %s',run_output_dir);
mkdir(run_output_dir);

% Load model constants, the mean continuum, catalog metadata, and spectra index once.
set_parameters_dr16
learned = load(fullfile(project_directory,'data','dr7','processed', ...
    'learned_model-C13-full.mat'),'rest_wavelengths','mu');
mu_interpolator = griddedInterpolant(learned.rest_wavelengths,learned.mu,'linear');
catalog = load(fullfile(processed_dir,'catalogDR16.mat'), ...
    'all_zqso_dr16','all_QSO_ID_dr16');
preloaded = matfile(fullfile(processed_dir,'preloaded_qsos_dr16.mat'));

fprintf('MAP doublet residual scoring starting.\n');
fprintf('p(CIV) > %.2f; line window +/- %g km/s; outer window +/- %g km/s.\n', ...
    p_civ_cut,line_half_window_kms,outer_half_window_kms);
fprintf('Selected filtered-test rows: %d-%d (%d QSOs maximum).\n', ...
    selected_test_rows(1),selected_test_rows(end),numel(selected_test_rows));
fprintf('Found %d processed batches. Output folder: %s\n', ...
    numel(batch_files),run_output_dir);

for batch_ind = 1:numel(batch_files)
    batch_name = batch_files(batch_ind).name;
    chunk_start = chunk_ranges(batch_ind,1);
    chunk_end = chunk_ranges(batch_ind,2);
    batch_test_rows = selected_test_rows(selected_test_rows>=chunk_start & ...
        selected_test_rows<=chunk_end);
    if isempty(batch_test_rows)
        continue
    end
    fprintf('\nBatch %d/%d: %s (test rows %d-%d)\n', ...
        batch_ind,numel(batch_files),batch_name,chunk_start,chunk_end);
    batch_timer = tic;

    % Load this processed batch once. Find all qualifying MAP candidates at once.
    saved = load(fullfile(batch_files(batch_ind).folder,batch_name), ...
        'p_c4','p_no_c4','map_z_c4L2','map_N_c4L2','map_sigma_c4L2');
    selected_chunk_rows = (batch_test_rows(:) - chunk_start + 1);
    assert(all(selected_chunk_rows>=1 & selected_chunk_rows<=size(saved.p_c4,1)) && ...
        all(batch_test_rows(:)<=numel(eligible_parent_rows)), ...
        'Selected filtered-test rows are outside this batch or the row mapping.');
    selected_p = saved.p_c4(selected_chunk_rows,:);
    selected_map_z = saved.map_z_c4L2(selected_chunk_rows,:);
    selected_map_N = saved.map_N_c4L2(selected_chunk_rows,:);
    selected_map_sigma = saved.map_sigma_c4L2(selected_chunk_rows,:);
    valid_map = isfinite(selected_map_z) & isfinite(selected_map_N) & ...
        isfinite(selected_map_sigma) & selected_map_N>0 & selected_map_sigma>0;
    [selected_row_index,candidate_slots] = find( ...
        isfinite(selected_p) & selected_p>p_civ_cut & valid_map);
    selected_test_rows_for_candidates = batch_test_rows(:);
    candidate_test_rows = selected_test_rows_for_candidates(selected_row_index);
    candidate_chunk_rows = selected_chunk_rows(selected_row_index);
    candidate_parent_rows = eligible_parent_rows(candidate_test_rows);

    % Sort by QSO then slot. The flat loop below can reuse each spectrum for
    % every candidate belonging to that QSO without nested QSO/slot loops.
    [~,job_order] = sortrows([candidate_test_rows,candidate_slots],[1 2]);
    candidate_test_rows = candidate_test_rows(job_order);
    candidate_chunk_rows = candidate_chunk_rows(job_order);
    candidate_parent_rows = candidate_parent_rows(job_order);
    candidate_slots = candidate_slots(job_order);
    num_candidates = numel(candidate_slots);
    fprintf('Candidates above cut with finite MAP parameters: %d\n',num_candidates);

    % Write one result CSV per batch, so completed batches remain available if
    % a later batch stops. Each QSO spectrum is read once and reused for its slots.
    output_csv = fullfile(run_output_dir,sprintf( ...
        'map_doublet_residual_S_%d_E_%d.csv',chunk_start,chunk_end));
    records = struct('test_row',{},'parent_row',{},'qso_id',{},'slot',{},'p_civ',{}, ...
        'map_z',{},'map_logN',{},'map_sigma',{}, ...
        'all_n_pixels',{},'all_chi_square',{},'all_mean_chi2_per_pixel',{},'all_rms_over_noise',{}, ...
        'line_n_pixels',{},'line_chi_square',{},'line_mean_chi2_per_pixel',{},'line_rms_over_noise',{}, ...
        'sideband_n_pixels',{},'sideband_chi_square',{}, ...
        'sideband_mean_chi2_per_pixel',{},'sideband_rms_over_noise',{});

    if num_candidates > 0
        % Read one contiguous parent-row span for each spectrum field before
        % scoring. The candidate loop below does not touch the MAT file.
        first_parent_row = min(candidate_parent_rows);
        last_parent_row = max(candidate_parent_rows);
        fprintf('Preloading spectrum data for %d candidate QSOs from parent rows %d-%d...\n', ...
            numel(unique(candidate_parent_rows)),first_parent_row,last_parent_row);
        preload_timer = tic;
        wavelength_cells = preloaded.all_wavelengths(first_parent_row:last_parent_row,1);
        flux_cells = preloaded.all_flux(first_parent_row:last_parent_row,1);
        variance_cells = preloaded.all_noise_variance(first_parent_row:last_parent_row,1);
        mask_cells = preloaded.all_pixel_mask(first_parent_row:last_parent_row,1);
        sigma_cells = preloaded.all_sigma_pixel(first_parent_row:last_parent_row,1);
        candidate_cache_index = candidate_parent_rows-first_parent_row+1;
        batch_preload_time = toc(preload_timer);
        fprintf('All five spectrum fields preloaded in %.1f seconds. Scoring now from memory.\n', ...
            batch_preload_time);
        total_preload_time = total_preload_time + batch_preload_time;

        % This is a single flat candidate loop; no MAT-file reads occur here.
        for candidate_ind = 1:num_candidates
            candidate_timer = tic;
            test_row = candidate_test_rows(candidate_ind);
            row = candidate_chunk_rows(candidate_ind);
            parent_row = candidate_parent_rows(candidate_ind);
            slot = candidate_slots(candidate_ind);
            cache_index = candidate_cache_index(candidate_ind);
            wavelength = wavelength_cells{cache_index};
            flux = flux_cells{cache_index};
            variance = variance_cells{cache_index};
            pixel_mask = logical(mask_cells{cache_index}(:));
            sigma_pixel = sigma_cells{cache_index}(:);
            z_qso = catalog.all_zqso_dr16(parent_row);

            map_z = saved.map_z_c4L2(row,slot);
            map_logN = saved.map_N_c4L2(row,slot);
            map_sigma = saved.map_sigma_c4L2(row,slot);

            % Build the exclusion mask for every other doublet-winning slot
            % at once, rather than looping over slots for each candidate.
            other_slots = isfinite(saved.p_c4(row,:)) & ...
                isfinite(saved.p_no_c4(row,:)) & ...
                saved.p_c4(row,:) > saved.p_no_c4(row,:) & ...
                isfinite(saved.map_z_c4L2(row,:));
            other_slots(slot) = false;
            this_pixel_mask = pixel_mask;
            if any(other_slots)
                this_pixel_mask = this_pixel_mask | mask_doublet_pixels( ...
                    wavelength,saved.map_z_c4L2(row,other_slots), ...
                    other_candidate_mask_kms);
            end

            % Reconstruct only the MAP profile on the two-line region.
            pixel_region = make_pair_region(wavelength,z_qso,map_z, ...
                outer_half_window_kms+model_buffer_kms,min_lambda,max_lambda);
            fit_timer = tic;
            [model,wavelength_used,flux_used,variance_used,mask_used] = ...
                civ_posterior_model_draws(wavelength,flux,variance,this_pixel_mask, ...
                sigma_pixel,z_qso,map_z,map_logN,map_sigma,mu_interpolator, ...
                min_lambda,max_lambda,nAVG,width,pixel_spacing,pixel_region);

            result = score_civ_pair_map_residual(wavelength_used,flux_used, ...
                model(:,1),variance_used,mask_used,map_z, ...
                line_half_window_kms,outer_half_window_kms);
            fit_elapsed = toc(fit_timer);
            candidate_elapsed = toc(candidate_timer);
            total_fit_time = total_fit_time + fit_elapsed;
            total_candidate_time = total_candidate_time + candidate_elapsed;
            num_candidates_processed = num_candidates_processed + 1;
            fprintf('  %d/%d row %d slot %d p=%.3f: process %.2f s (profile+score %.2f s); all %.3f, line %.3f, sideband %.3f RMS/noise.\n', ...
                candidate_ind,num_candidates,test_row,slot,saved.p_c4(row,slot), ...
                candidate_elapsed,fit_elapsed, ...
                result.all.rms_over_noise,result.line.rms_over_noise, ...
                result.sideband.rms_over_noise);

            qso_id = catalog.all_QSO_ID_dr16{parent_row};
            records(end+1) = struct( ... %#ok<SAGROW>
                'test_row',test_row,'parent_row',parent_row,'qso_id',string(qso_id), ...
                'slot',slot,'p_civ',saved.p_c4(row,slot), ...
                'map_z',map_z,'map_logN',map_logN,'map_sigma',map_sigma, ...
                'all_n_pixels',result.all.n_pixels, ...
                'all_chi_square',result.all.chi_square, ...
                'all_mean_chi2_per_pixel',result.all.mean_chi_square_per_pixel, ...
                'all_rms_over_noise',result.all.rms_over_noise, ...
                'line_n_pixels',result.line.n_pixels, ...
                'line_chi_square',result.line.chi_square, ...
                'line_mean_chi2_per_pixel',result.line.mean_chi_square_per_pixel, ...
                'line_rms_over_noise',result.line.rms_over_noise, ...
                'sideband_n_pixels',result.sideband.n_pixels, ...
                'sideband_chi_square',result.sideband.chi_square, ...
                'sideband_mean_chi2_per_pixel',result.sideband.mean_chi_square_per_pixel, ...
                'sideband_rms_over_noise',result.sideband.rms_over_noise);
        end
    end

    % Write to a temporary file in the same directory, then rename it into
    % place. This avoids leaving a partial CSV if writing is interrupted.
    temporary_csv = [tempname(run_output_dir) '.csv'];
    writetable(struct2table(records),temporary_csv);
    [move_ok,move_message] = movefile(temporary_csv,output_csv);
    assert(move_ok,'Could not finalize score file %s: %s',output_csv,move_message);
    if isempty(records)
        fprintf('No candidates passed the cut; saved an empty result table to %s\n',output_csv);
    else
        fprintf('Saved %d candidate scores to %s\n',numel(records),output_csv);
    end
    fprintf('Batch %d-%d total elapsed time: %.1f seconds.\n', ...
        chunk_start,chunk_end,toc(batch_timer));
    clear saved selected_p selected_map_z selected_map_N selected_map_sigma
    clear candidate_test_rows candidate_chunk_rows candidate_parent_rows candidate_slots
    clear candidate_cache_index wavelength_cells flux_cells variance_cells mask_cells sigma_cells
end

fprintf('\nAll processed batches finished.\n');
fprintf('Candidates scored: %d\n',num_candidates_processed);
fprintf('Total candidate-processing time: %.1f seconds.\n',total_candidate_time);
fprintf('  Of that, profile reconstruction + scoring: %.1f seconds.\n',total_fit_time);
fprintf('Spectrum preload time: %.1f seconds.\n',total_preload_time);
fprintf('Total launcher runtime: %.1f seconds.\n',toc(run_timer));

function pixel_region = make_pair_region(wavelength,z_qso,z_abs,half_window_kms,min_lambda,max_lambda)
% Select the pair windows in observed wavelength, restricted to model domain.
c_kms = 299792.458;
lambda0 = [1548.1949462890625,1550.77001953125];
rest = wavelength(:) ./ (1+z_qso);
pixel_region = rest>=min_lambda & rest<=max_lambda;
in_pair = false(size(pixel_region));
for line_ind = 1:2
    center = lambda0(line_ind)*(1+z_abs);
    velocity = c_kms .* (wavelength(:)./center - 1);
    in_pair = in_pair | abs(velocity)<=half_window_kms;
end
pixel_region = pixel_region & in_pair;
end

function masked = mask_doublet_pixels(wavelength,z_abs,half_window_kms)
% Mark pixels close to either member of one or more other fitted doublets.
c_kms = 299792.458;
lambda0 = [1548.1949462890625,1550.77001953125];
line_centers = lambda0(:) * (1+z_abs(:)');
line_centers = line_centers(:)';
velocity = c_kms .* (bsxfun(@rdivide,wavelength(:),line_centers) - 1);
masked = any(abs(velocity)<=half_window_kms,2);
end
