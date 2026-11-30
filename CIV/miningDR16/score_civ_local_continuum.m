function result = score_civ_local_continuum(wavelength, flux, noise_variance, ...
    pixel_mask, sigma_pixel, z_qso, z_abs, continuum_mean, continuum_modes, ...
    other_z_abs, settings)
%SCORE_CIV_LOCAL_CONTINUUM Flag large continuum residuals beside a CIV pair.
%   The continuum is estimated from the saved low-rank null-continuum model,
%   conditioning only on usable pixels outside the candidate's exclusion
%   region and previously detected doublets. The two outer sidebands are then
%   compared with that continuum. No Voigt profile is evaluated.
%
%   The warning score is the larger sideband value of:
%       abs(median((flux-continuum)./continuum)) / median(noise./continuum)
%   A candidate is flagged when this score reaches settings.warning_cut.

    c_kms = 299792.458;
    lambda0 = [1548.1949462890625, 1550.77001953125];

    wavelength = wavelength(:);
    flux = flux(:);
    noise_variance = noise_variance(:);
    pixel_mask = logical(pixel_mask(:));
    sigma_pixel = sigma_pixel(:);
    continuum_mean = continuum_mean(:);

    n_pixels = numel(wavelength);
    if any([numel(flux),numel(noise_variance),numel(pixel_mask), ...
            numel(sigma_pixel),numel(continuum_mean)] ~= n_pixels) || ...
            size(continuum_modes,1) ~= n_pixels
        error('Spectrum and continuum-model arrays must align pixel by pixel.');
    end
    if size(continuum_modes,2) < 1
        error('continuum_modes must contain at least one mode.');
    end
    validateattributes(z_qso,{'numeric'},{'scalar','real','finite','>=',0});
    validateattributes(z_abs,{'numeric'},{'scalar','real','finite','>=',0});

    valid = ~pixel_mask & sigma_pixel > 0 & isfinite(wavelength) & ...
        isfinite(flux) & isfinite(noise_variance) & noise_variance > 0 & ...
        isfinite(continuum_mean) & all(isfinite(continuum_modes),2);
    rest_wavelength = wavelength ./ (1+z_qso);
    valid = valid & rest_wavelength >= settings.min_lambda & ...
        rest_wavelength <= settings.max_lambda;

    % Fit the continuum model without using pixels near this CIV pair.
    fit_pixels = valid;
    target_centers = lambda0 .* (1+z_abs);
    for line_ind = 1:2
        target_velocity = c_kms .* (wavelength ./ target_centers(line_ind) - 1);
        fit_pixels = fit_pixels & ...
            abs(target_velocity) > settings.fit_exclusion_kms;
    end

    % Keep known doublets out of the continuum fit and sideband statistics.
    other_z_abs = other_z_abs(:);
    for other_ind = 1:numel(other_z_abs)
        if ~isfinite(other_z_abs(other_ind)) || other_z_abs(other_ind) < 0
            continue
        end
        other_centers = lambda0 .* (1+other_z_abs(other_ind));
        for line_ind = 1:2
            other_velocity = c_kms .* (wavelength ./ other_centers(line_ind) - 1);
            near_other = abs(other_velocity) <= settings.other_absorber_mask_kms;
            fit_pixels = fit_pixels & ~near_other;
            valid = valid & ~near_other;
        end
    end

    result = struct('scorable',false,'flag',false,'warning_score',NaN, ...
        'fit_n_pixels',nnz(fit_pixels),'blue_n_pixels',0,'red_n_pixels',0, ...
        'blue_median_fractional_offset',NaN,'red_median_fractional_offset',NaN, ...
        'blue_median_fractional_noise',NaN,'red_median_fractional_noise',NaN, ...
        'blue_offset_over_noise',NaN,'red_offset_over_noise',NaN, ...
        'warning_cut',settings.warning_cut);

    if result.fit_n_pixels < settings.min_continuum_fit_pixels
        return
    end

    % Conditional mean of the learned low-rank continuum model:
    % F ~ N(mu, M*M' + diag(noise_variance)), with unit Gaussian mode priors.
    modes_fit = continuum_modes(fit_pixels,:);
    variance_fit = noise_variance(fit_pixels);
    residual_fit = flux(fit_pixels) - continuum_mean(fit_pixels);
    weighted_modes = bsxfun(@rdivide,modes_fit,variance_fit);
    normal_matrix = eye(size(modes_fit,2)) + modes_fit' * weighted_modes;
    rhs = modes_fit' * (residual_fit ./ variance_fit);
    mode_mean = normal_matrix \ rhs;
    continuum_fit = continuum_mean + continuum_modes * mode_mean;

    % Only use the outer sides of the doublet, away from both line cores.
    velocity_1548 = c_kms .* (wavelength ./ target_centers(1) - 1);
    velocity_1550 = c_kms .* (wavelength ./ target_centers(2) - 1);
    blue_sideband = valid & velocity_1548 >= -settings.sideband_outer_kms & ...
        velocity_1548 <= -settings.sideband_inner_kms;
    red_sideband = valid & velocity_1550 >= settings.sideband_inner_kms & ...
        velocity_1550 <= settings.sideband_outer_kms;

    result = score_one_sideband(result,blue_sideband,flux,noise_variance, ...
        continuum_fit,'blue',settings.min_sideband_pixels);
    result = score_one_sideband(result,red_sideband,flux,noise_variance, ...
        continuum_fit,'red',settings.min_sideband_pixels);

    sideband_scores = [result.blue_offset_over_noise,result.red_offset_over_noise];
    sideband_scores = sideband_scores(isfinite(sideband_scores));
    if isempty(sideband_scores)
        return
    end
    result.scorable = true;
    result.warning_score = max(sideband_scores);
    result.flag = result.warning_score >= settings.warning_cut;
end

function result = score_one_sideband(result,sideband,flux,variance,continuum,label,min_pixels)
    n_name = [label '_n_pixels'];
    offset_name = [label '_median_fractional_offset'];
    noise_name = [label '_median_fractional_noise'];
    score_name = [label '_offset_over_noise'];
    result.(n_name) = nnz(sideband);
    if result.(n_name) < min_pixels
        return
    end

    usable = sideband & isfinite(continuum) & continuum > 0;
    if nnz(usable) < min_pixels
        return
    end
    fractional_residual = (flux(usable)-continuum(usable))./continuum(usable);
    fractional_noise = sqrt(variance(usable))./continuum(usable);
    median_offset = median(fractional_residual,'omitnan');
    median_noise = median(fractional_noise,'omitnan');
    if ~isfinite(median_offset) || ~isfinite(median_noise) || median_noise <= 0
        return
    end
    result.(offset_name) = median_offset;
    result.(noise_name) = median_noise;
    result.(score_name) = abs(median_offset)/median_noise;
end
