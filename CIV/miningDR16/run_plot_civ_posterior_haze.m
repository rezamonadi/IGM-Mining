% RUN_PLOT_CIV_POSTERIOR_HAZE
% Make separate diagnostic plots from saved C IV posterior draws.
% This script does not call either absorber-search processor.

% Rows are 1-based rows in the filtered DR16 test set. Edit this list to
% choose which processed sightlines to plot; all saved candidate slots for
% each selected sightline are considered.
inspection_test_rows = [4 5 8 9 11 12 16 18 21 22 23 24 34 35 43 48 49 50 51 55 ...
    58 59 60 71 76 78 79 81 83 85 88 89 90 91 93 94 97 101 104 107 109 114 ...
    116 118 122 130 136 143 144 145 155 157 158 160 162 165 171 173 174 175 ...
    178 179 180 190 191 196 199 204 205 209 211 212 215 216 219 223 230 231 ...
    237 238 241 245 248 253 257 258 261 266 272 273 277 287 293 302 313 317 ...
    319 324 326 327];
% Keep candidates above this saved posterior probability.
plot_p_civ_cut = 0.85;

% Plot window extends this far from each doublet line center.
plot_half_window_kms = 3000;
% Plot a spread of 32 saved posterior draws to keep the overlay readable.
max_draws_to_plot = 32;

% Read saved processed chunks and write plots into a new directory.
processed_dir = fullfile(pwd,'data','dr16','processed');
chunk_dir = fullfile(processed_dir,'processed_qsos_tst_REW_fine_doublet_only_S_*_E_*.mat');
chunk_files = dir(chunk_dir);
output_dir = fullfile(processed_dir,'posterior_haze_inspection');
if ~isfolder(output_dir), mkdir(output_dir); end

% Stop early when the requested saved products or compiled model are absent.
assert(~isempty(chunk_files),'No doublet-only processed MAT chunks were found.');
assert(exist('voigt_iP_transition','file')==3, ...
    'Compile voigt_iP_transition before making posterior model plots.');
fprintf('Posterior haze plotter starting.\n');
fprintf('Requested QSO rows: %d; p(CIV) cut: > %.2f; output: %s\n', ...
    numel(inspection_test_rows),plot_p_civ_cut,output_dir);
fprintf('Plotting at most %d evenly spaced posterior draws per candidate.\n',max_draws_to_plot);
fprintf('Found %d processed chunk files; each selected candidate uses saved posterior draws.\n', ...
    numel(chunk_files));

% Load only the saved model mean and catalog metadata needed for plotting.
set_parameters_dr16
learned = load('data/dr7/processed/learned_model-C13-full.mat', ...
    'rest_wavelengths','mu');
mu_interpolator = griddedInterpolant(learned.rest_wavelengths,learned.mu,'linear');
catalog = load('data/dr16/processed/catalogDR16.mat', ...
    'all_zqso_dr16','all_QSO_ID_dr16');
preloaded = matfile(fullfile(processed_dir,'preloaded_qsos_dr16.mat'));

% Sort chunk files by their first filtered-test row.
chunk_starts = nan(numel(chunk_files),1);
for file_ind = 1:numel(chunk_files)
    token = regexp(chunk_files(file_ind).name,'_S_(\d+)_E_(\d+)\.mat$','tokens','once');
    assert(~isempty(token),'Cannot read chunk range from %s.',chunk_files(file_ind).name);
    chunk_starts(file_ind) = str2double(token{1});
end
[~,file_order] = sort(chunk_starts);
chunk_files = chunk_files(file_order);
chunk_starts = chunk_starts(file_order);

% Visit each processed chunk and select requested test rows inside it.
num_plots = 0;
processed_rows = [];
qualified_candidates = 0;
for file_ind = 1:numel(chunk_files)
    chunk_path = fullfile(chunk_files(file_ind).folder,chunk_files(file_ind).name);
    chunk_end_token = regexp(chunk_files(file_ind).name,'_E_(\d+)\.mat$','tokens','once');
    chunk_start = chunk_starts(file_ind);
    chunk_end = str2double(chunk_end_token{1});
    rows_in_chunk = inspection_test_rows(inspection_test_rows >= chunk_start & ...
        inspection_test_rows <= chunk_end);
    if isempty(rows_in_chunk)
        fprintf('Skipping chunk %s (no requested rows in %d-%d).\n', ...
            chunk_files(file_ind).name,chunk_start,chunk_end);
        continue
    end
    fprintf('Opening chunk %d/%d: %s; contains %d requested rows.\n', ...
        file_ind,numel(chunk_files),chunk_files(file_ind).name,numel(rows_in_chunk));

    % Load only candidate probabilities, matched posterior draws, and row map.
    saved = load(chunk_path,'p_c4','map_z_c4L2','map_N_c4L2','map_sigma_c4L2', ...
        'posterior_z_c4L2_draws', ...
        'posterior_logN_c4L2_draws','posterior_sigma_c4L2_draws','test_ind');
    eligible_parent_rows = find(saved.test_ind);

    for test_row = rows_in_chunk
        chunk_row = test_row - chunk_start + 1;
        assert(chunk_row <= size(saved.p_c4,1) && test_row <= numel(eligible_parent_rows), ...
            'Requested row %d is outside the saved chunk/test mapping.',test_row);
        parent_row = eligible_parent_rows(test_row);
        qso_id = catalog.all_QSO_ID_dr16{parent_row};
        fprintf('  Row %d/%d (test row %d, QSO %s): checking components...\n', ...
            find(inspection_test_rows==test_row,1),numel(inspection_test_rows),test_row,qso_id);
        processed_rows(end+1) = test_row; %#ok<SAGROW>

        % Read just this sightline's preloaded spectrum cells from the large MAT.
        wavelength_cell = preloaded.all_wavelengths(parent_row,1);
        flux_cell = preloaded.all_flux(parent_row,1);
        variance_cell = preloaded.all_noise_variance(parent_row,1);
        mask_cell = preloaded.all_pixel_mask(parent_row,1);
        sigma_cell = preloaded.all_sigma_pixel(parent_row,1);
        wavelength = wavelength_cell{1};
        flux = flux_cell{1};
        noise_variance = variance_cell{1};
        pixel_mask = mask_cell{1};
        sigma_pixel = sigma_cell{1};

        % Check every saved component with p(CIV) above the requested cut.
        for slot = 1:size(saved.p_c4,2)
            p_civ = saved.p_c4(chunk_row,slot);
            z_draws = reshape(saved.posterior_z_c4L2_draws(chunk_row,:,slot),1,[]);
            logN_draws = reshape(saved.posterior_logN_c4L2_draws(chunk_row,:,slot),1,[]);
            sigma_draws = reshape(saved.posterior_sigma_c4L2_draws(chunk_row,:,slot),1,[]);
            valid_draw = isfinite(z_draws) & isfinite(logN_draws) & isfinite(sigma_draws);
            if ~isfinite(p_civ) || p_civ <= plot_p_civ_cut
                fprintf('    Slot %d skipped: p(CIV)=%g is not above %.2f.\n', ...
                    slot,p_civ,plot_p_civ_cut);
                continue
            end
            if ~any(valid_draw)
                fprintf('    Slot %d skipped: no finite matched posterior draws.\n',slot);
                continue
            end
            qualified_candidates = qualified_candidates + 1;
            valid_draw_ind = find(valid_draw);
            selected_positions = unique(round(linspace(1,numel(valid_draw_ind), ...
                min(max_draws_to_plot,numel(valid_draw_ind)))));
            selected_draw_ind = valid_draw_ind(selected_positions);
            fprintf('    Slot %d qualifies: p(CIV)=%.4f; rebuilding %d of %d valid matched draws...\n', ...
                slot,p_civ,numel(selected_draw_ind),numel(valid_draw_ind));

            % Preserve matching z, logN, and sigma values from each posterior draw.
            [model_draws,wavelength_used,flux_used,~,mask_used] = ...
                civ_posterior_model_draws(wavelength,flux,noise_variance,pixel_mask, ...
                sigma_pixel,catalog.all_zqso_dr16(parent_row),z_draws(selected_draw_ind), ...
                logN_draws(selected_draw_ind),sigma_draws(selected_draw_ind),mu_interpolator, ...
                min_lambda,max_lambda,nAVG,width,pixel_spacing);

            % Reconstruct the saved MAP profile on the same native pixels.
            map_z = saved.map_z_c4L2(chunk_row,slot);
            map_logN = saved.map_N_c4L2(chunk_row,slot);
            map_sigma = saved.map_sigma_c4L2(chunk_row,slot);
            assert(isfinite(map_z) && isfinite(map_logN) && isfinite(map_sigma), ...
                'Candidate row %d slot %d has missing MAP parameters.',test_row,slot);
            [map_draw,~,~,~,~] = civ_posterior_model_draws(wavelength,flux, ...
                noise_variance,pixel_mask,sigma_pixel,catalog.all_zqso_dr16(parent_row), ...
                map_z,map_logN,map_sigma,mu_interpolator,min_lambda,max_lambda, ...
                nAVG,width,pixel_spacing);

            % Make one posterior-haze plot for this QSO component.
            plot_title = sprintf('Test row %d, QSO %s, slot %d, p(CIV)=%.3f, %d draws', ...
                test_row,catalog.all_QSO_ID_dr16{parent_row},slot,p_civ,numel(selected_draw_ind));
            plot_file = fullfile(output_dir,sprintf( ...
                'testrow_%06d_slot_%d_pc4_%.3f_haze.png',test_row,slot,p_civ));
            plot_civ_posterior_haze(wavelength_used,flux_used,mask_used, ...
                model_draws,map_draw(:,1),z_draws(selected_draw_ind),plot_title,plot_file, ...
                plot_half_window_kms);
            fprintf('    Saved plot: %s\n',plot_file);
            num_plots = num_plots + 1;
        end
    end
end

missing_rows = setdiff(inspection_test_rows,processed_rows);
fprintf('Posterior-haze inspection finished.\n');
fprintf('Requested rows: %d; processed rows: %d; qualifying components: %d; plots saved: %d.\n', ...
    numel(inspection_test_rows),numel(unique(processed_rows)),qualified_candidates,num_plots);
if ~isempty(missing_rows)
    fprintf('Requested rows not found in processed chunks: %s\n',mat2str(missing_rows));
end
fprintf('Plot directory: %s\n',output_dir);
