function result = score_civ_pair_residual(wavelength, flux, model_flux, noise_variance, pixel_mask, z_abs, half_window_kms, n_fit_parameters, score_cutpoints)
%SCORE_CIV_PAIR_RESIDUAL Score the residual quality around a C IV doublet.
%   This calculates a noise-normalized chi-square for the combined region
%   around BOTH C IV lines. The two line windows are combined, so a pixel
%   that falls in both windows is counted only once.
%
%   INPUTS
%     wavelength        Observed-frame pixel wavelengths, in Angstrom.
%     flux              Continuum-normalized observed flux.
%     model_flux        Continuum-normalized fitted doublet model at pixels.
%     noise_variance    Variance of normalized flux at each pixel (sigma^2).
%     pixel_mask        true means exclude that pixel; [] means use all.
%     z_abs             Candidate absorber redshift.
%     half_window_kms   Half-width around each line included in the statistic.
%     n_fit_parameters  Number of fitted parameters to subtract from N pixels
%                       when calculating reduced chi-square (often 3 for
%                       logN, redshift, and line width; choose deliberately).
%     score_cutpoints   Three increasing reduced-chi-square boundaries
%                       [good_max, acceptable_max, poor_max].
%
%   SCORE MAPPING
%     reduced chi-square <= good_max       -> score 3
%     good_max < value <= acceptable_max  -> score 2
%     acceptable_max < value <= poor_max   -> score 1
%     value > poor_max                    -> score 0
%
%   This uses per-pixel variances as if pixels were independent. It does not
%   include the low-rank covariance used by the processor likelihood, so use
%   it as a diagnostic ranking until calibrated against representative data.

    % Speed of light in km/s, matching the processor's velocity convention.
    c_kms = 299792.458;

    % Rest-frame wavelengths from set_parameters_dr16.m.
    lambda0 = [1548.1949462890625, 1550.77001953125];

    % Check input types, dimensions, and scalar parameter ranges.
    validateattributes(wavelength, {'numeric'}, {'vector','real','finite'});
    validateattributes(flux, {'numeric'}, {'vector','real'});
    validateattributes(model_flux, {'numeric'}, {'vector','real'});
    validateattributes(noise_variance, {'numeric'}, {'vector','real'});
    validateattributes(z_abs, {'numeric'}, {'scalar','real','finite','>=',0});
    validateattributes(half_window_kms, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(n_fit_parameters, {'numeric'}, {'scalar','real','finite','integer','nonnegative'});
    validateattributes(score_cutpoints, {'numeric'}, {'vector','numel',3,'real','finite'});

    % Make each pixel array a column so logical indexing lines up.
    wavelength = wavelength(:);
    flux = flux(:);
    model_flux = model_flux(:);
    noise_variance = noise_variance(:);

    % Ensure every input spectrum array has the same number of pixels.
    n_pixels_total = numel(wavelength);
    if numel(flux) ~= n_pixels_total || numel(model_flux) ~= n_pixels_total || ...
            numel(noise_variance) ~= n_pixels_total
        error('wavelength, flux, model_flux, and noise_variance must have equal lengths.');
    end

    % Treat an omitted mask as no masked pixels.
    if isempty(pixel_mask)
        pixel_mask = false(size(wavelength));
    else
        % Otherwise require one mask value per pixel and convert 0/1 to logical.
        validateattributes(pixel_mask, {'logical','numeric'}, {'vector','numel',n_pixels_total});
        pixel_mask = logical(pixel_mask(:));
    end

    % Keep score thresholds in the order supplied and require increasing cuts.
    score_cutpoints = score_cutpoints(:);
    if any(score_cutpoints < 0) || any(diff(score_cutpoints) <= 0)
        error('score_cutpoints must be three strictly increasing nonnegative values.');
    end

    % A pixel is usable only when unmasked and all values are finite, with
    % positive variance so its noise-normalized residual is defined.
    usable = ~pixel_mask & isfinite(wavelength) & wavelength > 0 & ...
        isfinite(flux) & isfinite(model_flux) & ...
        isfinite(noise_variance) & noise_variance > 0;

    % Sort wavelength and apply the identical ordering to every pixel array.
    [wavelength, order] = sort(wavelength);
    flux = flux(order);
    model_flux = model_flux(order);
    noise_variance = noise_variance(order);
    usable = usable(order);

    % Start with NaNs to represent an unassessable spectrum/window.
    result = struct('score', NaN, 'chi_square', NaN, ...
        'reduced_chi_square', NaN, 'n_pixels', 0, ...
        'degrees_of_freedom', 0, 'assessable', false, ...
        'half_window_kms', half_window_kms, ...
        'n_fit_parameters', n_fit_parameters, ...
        'score_cutpoints', score_cutpoints(:)');

    % Fewer than two wavelength samples cannot define a pair window.
    if n_pixels_total < 2
        return
    end

    % Select the union of velocity windows around the 1548 and 1550 lines.
    in_pair_window = false(size(wavelength));
    for j = 1:2
        % Convert this transition's rest wavelength to observed wavelength.
        line_center = lambda0(j) * (1+z_abs);

        % Convert wavelength offset to the pipeline's non-relativistic velocity.
        velocity = c_kms .* (wavelength ./ line_center - 1);

        % Add pixels within this line's half-window to the pair selection.
        in_pair_window = in_pair_window | abs(velocity) <= half_window_kms;
    end

    % Only use valid, unmasked pixels inside either line window.
    use = usable & in_pair_window;

    % Store the number of pixels contributing to the pair statistic.
    result.n_pixels = nnz(use);

    % Degrees of freedom equal included pixels minus chosen fitted parameters.
    result.degrees_of_freedom = result.n_pixels - n_fit_parameters;

    % Reduced chi-square is undefined without positive degrees of freedom.
    if result.degrees_of_freedom <= 0
        return
    end

    % Residual is observed flux minus fitted model at each selected pixel.
    residual = flux(use) - model_flux(use);

    % Sum squared residuals divided by each pixel's variance.
    result.chi_square = sum((residual.^2) ./ noise_variance(use));

    % Divide chi-square by degrees of freedom for the reduced statistic.
    result.reduced_chi_square = result.chi_square / result.degrees_of_freedom;

    % Mark valid calculations as assessable before assigning the score.
    result.assessable = isfinite(result.reduced_chi_square);
    if ~result.assessable
        return
    end

    % Smaller reduced chi-square means residuals are closer to expected noise.
    if result.reduced_chi_square <= score_cutpoints(1)
        result.score = 3;
    elseif result.reduced_chi_square <= score_cutpoints(2)
        result.score = 2;
    elseif result.reduced_chi_square <= score_cutpoints(3)
        result.score = 1;
    else
        result.score = 0;
    end
end
