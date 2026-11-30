function result = score_civ_pair_map_residual(wavelength, flux, model_flux, ...
    noise_variance, pixel_mask, z_abs, line_half_window_kms, outer_half_window_kms)
%SCORE_CIV_PAIR_MAP_RESIDUAL Measure MAP-fit residuals in units of pixel noise.
%   The line region is the union of windows around both C IV transitions.
%   The sidebands are the remaining pixels between the line and outer windows.
%   Pixels masked by the processor or caller are excluded.
%
%   This returns chi-square and RMS/noise for the full region, line region,
%   and sidebands. RMS/noise near 1 means residual scatter is near the stated
%   pixel noise. This is a diagnostic using independent per-pixel variances;
%   it does not include the processor's low-rank continuum covariance.

c_kms = 299792.458;
lambda0 = [1548.1949462890625, 1550.77001953125];

validateattributes(wavelength, {'numeric'}, {'vector','real','finite'});
validateattributes(flux, {'numeric'}, {'vector','real'});
validateattributes(model_flux, {'numeric'}, {'vector','real'});
validateattributes(noise_variance, {'numeric'}, {'vector','real'});
validateattributes(z_abs, {'numeric'}, {'scalar','real','finite','>=',0});
validateattributes(line_half_window_kms, {'numeric'}, ...
    {'scalar','real','finite','positive'});
validateattributes(outer_half_window_kms, {'numeric'}, ...
    {'scalar','real','finite','positive'});

wavelength = wavelength(:);
flux = flux(:);
model_flux = model_flux(:);
noise_variance = noise_variance(:);
n = numel(wavelength);
if numel(flux) ~= n || numel(model_flux) ~= n || numel(noise_variance) ~= n
    error('Wavelength, flux, model, and noise variance must have equal lengths.');
end
if outer_half_window_kms <= line_half_window_kms
    error('Outer window must be wider than the line window.');
end

if isempty(pixel_mask)
    pixel_mask = false(n,1);
else
    validateattributes(pixel_mask, {'logical','numeric'}, {'vector','numel',n});
    pixel_mask = logical(pixel_mask(:));
end

% Build the union of both line windows so overlapping pixels count once.
in_line = false(n,1);
in_outer = false(n,1);
for line_ind = 1:2
    line_center = lambda0(line_ind) * (1 + z_abs);
    velocity = c_kms .* (wavelength ./ line_center - 1);
    in_line = in_line | abs(velocity) <= line_half_window_kms;
    in_outer = in_outer | abs(velocity) <= outer_half_window_kms;
end
in_sideband = in_outer & ~in_line;

usable = ~pixel_mask & isfinite(flux) & isfinite(model_flux) & ...
    isfinite(noise_variance) & noise_variance > 0;
standardized_residual = (flux - model_flux) ./ sqrt(noise_variance);

result = struct();
result.all = summarize_region(usable & in_outer, standardized_residual);
result.line = summarize_region(usable & in_line, standardized_residual);
result.sideband = summarize_region(usable & in_sideband, standardized_residual);
result.line_half_window_kms = line_half_window_kms;
result.outer_half_window_kms = outer_half_window_kms;
end

function summary = summarize_region(selected, standardized_residual)
% Return raw chi-square and residual RMS divided by the noise level.
values = standardized_residual(selected);
summary = struct('n_pixels',numel(values), 'chi_square',NaN, ...
    'mean_chi_square_per_pixel',NaN, 'rms_over_noise',NaN);
if isempty(values)
    return
end
summary.chi_square = sum(values.^2);
summary.mean_chi_square_per_pixel = mean(values.^2);
summary.rms_over_noise = sqrt(summary.mean_chi_square_per_pixel);
end
