function [model_draws, wavelength_unmasked, flux_unmasked, variance_unmasked, mask_unmasked] = civ_posterior_model_draws(wavelength, flux, noise_variance, pixel_mask, sigma_pixel, z_qso, z_draws, logN_draws, sigma_draws, mu_interpolator, min_lambda, max_lambda, nAVG, width, pixel_spacing, pixel_region)
%CIV_POSTERIOR_MODEL_DRAWS Reconstruct native-pixel models for joint CIV draws.
%   The three draw vectors must be paired: item i in each vector describes
%   one joint posterior draw. The returned model_draws(:,i) is the fitted
%   normalized flux profile for that draw on the surviving native pixels.

    % Match the fine-grid sampling used by the DR16 processor.
    fine_factor = nAVG + 1;
    fine_width = width * fine_factor;

    % Ensure spectrum vectors are columns with matching entries.
    wavelength = wavelength(:);
    flux = flux(:);
    noise_variance = noise_variance(:);
    pixel_mask = logical(pixel_mask(:));
    sigma_pixel = sigma_pixel(:);
    if nargin < 16 || isempty(pixel_region)
        pixel_region = true(size(wavelength));
    else
        pixel_region = logical(pixel_region(:));
    end
    if numel(wavelength) ~= numel(flux) || numel(flux) ~= numel(noise_variance) || ...
            numel(wavelength) ~= numel(pixel_mask) || numel(wavelength) ~= numel(sigma_pixel) || ...
            numel(wavelength) ~= numel(pixel_region)
        error('All spectrum vectors must have equal lengths.');
    end

    % Select the same rest-wavelength domain used by the DR16 processor.
    rest_wavelength = wavelength ./ (1+z_qso);
    keep_domain = rest_wavelength >= min_lambda & rest_wavelength <= max_lambda & ...
        sigma_pixel > 0 & pixel_region;
    wavelength_unmasked = wavelength(keep_domain);
    flux_unmasked = flux(keep_domain);
    variance_unmasked = noise_variance(keep_domain);
    mask_unmasked = pixel_mask(keep_domain) | ~isfinite(flux_unmasked) | ...
        ~isfinite(variance_unmasked) | variance_unmasked <= 0;
    sigma_unmasked = sigma_pixel(keep_domain);

    % Check that posterior parameter vectors contain matched draw counts.
    z_draws = z_draws(:)';
    logN_draws = logN_draws(:)';
    sigma_draws = sigma_draws(:)';
    if numel(z_draws) ~= numel(logN_draws) || numel(z_draws) ~= numel(sigma_draws)
        error('z, logN, and sigma posterior draws must have equal lengths.');
    end
    if isempty(wavelength_unmasked) || isempty(z_draws)
        model_draws = nan(numel(wavelength_unmasked), numel(z_draws));
        return
    end

    % The processor refines the unmasked wavelength grid before convolution.
    wavelength_fine = finer(wavelength_unmasked, nAVG)';
    padded_wavelength_fine = [ ...
        logspace(log10(min(wavelength_unmasked)) - width*pixel_spacing, ...
        log10(min(wavelength_unmasked)) - pixel_spacing/fine_factor, fine_width)'; ...
        wavelength_fine; ...
        logspace(log10(max(wavelength_unmasked)) + pixel_spacing/fine_factor, ...
        log10(max(wavelength_unmasked)) + width*pixel_spacing, fine_width)' ];

    % Extend the instrumental-width array around the spectrum edges exactly
    % as in process_qsos_dr16_par_doublet_only.m.
    sigma_fine = [sigma_unmasked(1)*ones(fine_width,1); ...
        finer(sigma_unmasked,nAVG)'; sigma_unmasked(end)*ones(fine_width,1)];

    % These indices sample the convolved fine-grid profiles at SDSS pixels.
    fine_native_ind = 1:fine_factor:(1+(numel(wavelength_unmasked)-1)*fine_factor);

    % Evaluate the learned null-continuum mean on the retained pixels.
    continuum_mean = mu_interpolator(rest_wavelength(keep_domain));

    % Allocate one native-grid fitted model per matched posterior draw.
    model_draws = nan(numel(wavelength_unmasked), numel(z_draws));
    for draw_ind = 1:numel(z_draws)
        % Generate the instrument-convolved C IV doublet transmission profile.
        absorption_fine = voigt_iP_transition(padded_wavelength_fine, ...
            z_draws(draw_ind), 10.^logN_draws(draw_ind), 3, ...
            sigma_draws(draw_ind), sigma_fine, fine_factor);

        % Sample the returned profile at native pixels and multiply by the
        % learned continuum mean, matching the production processor model.
        absorption_native = absorption_fine(fine_native_ind);
        absorption_native(~isfinite(absorption_native)) = 1;
        model_draws(:,draw_ind) = continuum_mean(:) .* absorption_native(:);
    end
end
