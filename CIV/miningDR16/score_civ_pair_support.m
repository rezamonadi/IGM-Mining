function result = score_civ_pair_support(wavelength, flux, noise_variance, pixel_mask, z_abs, half_window_kms, score_cutpoints)
%SCORE_CIV_PAIR_SUPPORT Score observed-pixel support for a C IV doublet pair.
%   This helper asks whether the observed pixels show absorption at BOTH
%   expected C IV line positions. It does not compare the pixels with a
%   fitted model; that will be a separate residual diagnostic.
%
%   INPUTS
%     wavelength       Observed-frame pixel wavelengths, in Angstrom.
%     flux             Continuum-normalized observed flux at those pixels.
%     noise_variance   Variance of normalized flux at each pixel (sigma^2).
%     pixel_mask       true means exclude that pixel; [] means use all pixels.
%     z_abs            Candidate absorber redshift.
%     half_window_kms  Half-width of each line's measurement window.
%     score_cutpoints  Three increasing thresholds [T0 T1 T2] for scores 0-3.
%
%   OUTPUT
%     result            Structure with each line's REW, REW uncertainty,
%                       significance, pixel count, pair significance,
%                       score, and whether the score could be assessed.
%
%   The pair significance is the smaller of the two signed line
%   significances. Thus, a strong 1548 line cannot hide a missing 1550 line.
%   The significance is a ranking diagnostic, not a search-corrected false
%   positive probability. Correlated pixels can make it optimistic.

    % Speed of light in km/s; used to convert wavelength offset to velocity.
    c_kms = 299792.458;

    % Rest-frame vacuum wavelengths, copied from set_parameters_dr16.m.
    % The first value is the stronger 1548 Angstrom transition; the second
    % is the weaker 1550 Angstrom transition.
    lambda0 = [1548.1949462890625, 1550.77001953125];

    % Check that the main data inputs have the expected basic form.
    % Finite wavelength values are required; nonfinite flux/noise pixels
    % will instead be marked unusable below.
    validateattributes(wavelength, {'numeric'}, {'vector','real','finite'});
    validateattributes(flux, {'numeric'}, {'vector','real'});
    validateattributes(noise_variance, {'numeric'}, {'vector','real'});

    % Redshift must be nonnegative; the window width must be positive.
    validateattributes(z_abs, {'numeric'}, {'scalar','real','finite','>=',0});
    validateattributes(half_window_kms, {'numeric'}, {'scalar','real','finite','positive'});

    % Three finite numerical thresholds define the boundaries between the
    % four score labels. The actual threshold values still need calibration.
    validateattributes(score_cutpoints, {'numeric'}, {'vector','numel',3,'real','finite'});

    % Convert input vectors to columns so all later logical indexing aligns.
    wavelength = wavelength(:);
    flux = flux(:);
    noise_variance = noise_variance(:);

    % Every wavelength needs a matching flux and variance value.
    if numel(wavelength) ~= numel(flux) || numel(flux) ~= numel(noise_variance)
        error('wavelength, flux, and noise_variance must have equal lengths.');
    end

    % If the caller gives no mask, treat every pixel as initially unmasked.
    if isempty(pixel_mask)
        pixel_mask = false(size(wavelength));
    else
        % Otherwise require one mask value per pixel and convert 0/1 to logical.
        validateattributes(pixel_mask, {'logical','numeric'}, {'vector','numel',numel(wavelength)});
        pixel_mask = logical(pixel_mask(:));
    end

    % Store thresholds as a column and require increasing, nonnegative cuts.
    score_cutpoints = score_cutpoints(:);
    if any(score_cutpoints < 0) || any(diff(score_cutpoints) <= 0)
        error('score_cutpoints must be three strictly increasing values.');
    end

    % A pixel can contribute only if it is unmasked and its wavelength,
    % flux, and positive noise variance are all usable.
    usable = ~pixel_mask & isfinite(wavelength) & wavelength > 0 & ...
        isfinite(flux) & isfinite(noise_variance) & noise_variance > 0;

    % Sort pixels by wavelength. Apply the same ordering to flux, variance,
    % and the usability mask so the arrays remain matched.
    [wavelength, order] = sort(wavelength);
    flux = flux(order);
    noise_variance = noise_variance(order);
    usable = usable(order);

    % Estimate each pixel's wavelength width using midpoints between pixels.
    % These widths convert normalized flux deficits into equivalent widths.
    edges = nan(numel(wavelength)+1,1);
    if numel(wavelength) >= 2
        % Interior boundaries sit halfway between neighboring pixel centers.
        edges(2:end-1) = (wavelength(1:end-1)+wavelength(2:end))/2;
        % Extend the first and last pixel by half the nearest pixel spacing.
        edges(1) = wavelength(1) - (wavelength(2)-wavelength(1))/2;
        edges(end) = wavelength(end) + (wavelength(end)-wavelength(end-1))/2;
    end
    % Each pixel width is its right edge minus its left edge.
    pixel_width = diff(edges);

    % Start with an unassessable result. NaN score distinguishes insufficient
    % data from a real score of zero; line arrays are ordered 1548, then 1550.
    result = struct('score', NaN, 'pair_significance', NaN, ...
        'ew_rest', nan(1,2), 'ew_uncertainty_rest', nan(1,2), ...
        'line_significance', nan(1,2), 'n_pixels', zeros(1,2), ...
        'assessable', false, 'half_window_kms', half_window_kms, ...
        'score_cutpoints', score_cutpoints(:)');

    % Fewer than two wavelength samples cannot define pixel widths.
    if numel(wavelength) < 2
        return
    end

    % Measure each line separately using the same velocity half-window.
    for j = 1:2
        % Convert this line's rest wavelength to the observed wavelength.
        center = lambda0(j) * (1+z_abs);

        % Convert wavelength offset to the pipeline's non-relativistic
        % velocity convention: v/c = (lambda-lambda_center)/lambda_center.
        velocity = c_kms .* (wavelength ./ center - 1);

        % Keep pixels whose centers fall inside this line's window.
        in_window = abs(velocity) <= half_window_kms;

        % A pixel must be both usable and in the current line window.
        use = usable & in_window;

        % Record how many actual pixels support this line measurement.
        result.n_pixels(j) = nnz(use);

        % Fewer than two usable pixels is too little for this score.
        if result.n_pixels(j) < 2
            return
        end

        % Convert observed-frame pixel widths to absorber rest-frame widths.
        dlam_rest = pixel_width(use) ./ (1+z_abs);

        % Sum continuum deficit times pixel width: positive means absorption;
        % negative means the observed flux is, overall, above the continuum.
        result.ew_rest(j) = sum((1-flux(use)) .* dlam_rest);

        % Propagate independent pixel variances into an REW uncertainty.
        result.ew_uncertainty_rest(j) = sqrt(sum(noise_variance(use) .* dlam_rest.^2));

        % Express the observed REW in units of its estimated uncertainty.
        result.line_significance(j) = result.ew_rest(j) ./ result.ew_uncertainty_rest(j);
    end

    % Do not assign a score if the calculations produced invalid values.
    if any(~isfinite(result.line_significance)) || any(result.ew_uncertainty_rest <= 0)
        return
    end

    % The weaker evidence of the two lines defines pair support.
    result.pair_significance = min(result.line_significance);
    result.assessable = true;

    % Map the pair significance to a 0-3 score using caller-supplied cuts.
    % Nonpositive support always gets zero. Otherwise each cut advances one
    % score level; the largest values receive score 3.
    if result.pair_significance <= 0 || result.pair_significance < score_cutpoints(1)
        result.score = 0;
    elseif result.pair_significance < score_cutpoints(2)
        result.score = 1;
    elseif result.pair_significance < score_cutpoints(3)
        result.score = 2;
    else
        result.score = 3;
    end
end
