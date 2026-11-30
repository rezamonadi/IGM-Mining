function plot_civ_posterior_haze(wavelength, flux, pixel_mask, model_draws, map_model, z_draws, title_text, output_file, half_window_kms)
%PLOT_CIV_POSTERIOR_HAZE Overlay posterior-doublet models on observed flux.
%   Every column in MODEL_DRAWS is drawn as a light line. MAP_MODEL is
%   overlaid as a bold comparison. Observed unmasked flux is drawn as stairs.

    % Convert pixel inputs to columns for consistent indexing.
    wavelength = wavelength(:);
    flux = flux(:);
    pixel_mask = logical(pixel_mask(:));

    % Verify that flux, masks, and posterior profiles share the same pixels.
    if numel(wavelength) ~= numel(flux) || numel(wavelength) ~= numel(pixel_mask) || ...
            size(model_draws,1) ~= numel(wavelength) || size(model_draws,2) ~= numel(z_draws) || ...
            numel(map_model) ~= numel(wavelength)
        error('Spectrum vectors and posterior model draws have incompatible sizes.');
    end

    % Use the median posterior redshift to center the displayed doublet window.
    z_center = median(z_draws,'omitnan');
    c_kms = 299792.458;
    lambda0 = [1548.1949462890625, 1550.77001953125];
    show_pixels = false(size(wavelength));
    for line_ind = 1:2
        center = lambda0(line_ind)*(1+z_center);
        show_pixels = show_pixels | abs(c_kms*(wavelength./center-1)) <= half_window_kms;
    end

    % Convert wavelength to the redshift coordinate used by pltQSOv2.
    x = wavelength./lambda0(1)-1;
    plot_ind = show_pixels & isfinite(flux);
    valid_ind = plot_ind & ~pixel_mask;
    masked_ind = plot_ind & pixel_mask;
    if ~any(valid_ind) || ~any(isfinite(model_draws(:)))
        error('There are no usable flux pixels or finite posterior models to plot.');
    end

    % Pointwise median summarizes the posterior fitted profiles at each pixel.
    posterior_median = median(model_draws,2,'omitnan');

    % Make a white-background figure and close it automatically on return.
    fig = figure('Visible','off','Color','w');
    cleanup = onCleanup(@() close(fig)); %#ok<NASGU>
    ax = axes(fig);
    hold(ax,'on');

    % Overlay all saved posterior model draws in a pale color.
    for draw_ind = 1:size(model_draws,2)
        plot(ax,x(plot_ind),model_draws(plot_ind,draw_ind), ...
            'Color',[0.94 0.72 0.55],'LineWidth',0.35, ...
            'HandleVisibility','off');
    end

    % Draw unmasked observed flux as stairs; NaNs break stairs at masked pixels.
    flux_stairs = flux;
    flux_stairs(pixel_mask | ~isfinite(flux_stairs)) = NaN;
    stairs(ax,x(plot_ind),flux_stairs(plot_ind),'Color',[0.10 0.50 0.78], ...
        'LineWidth',1.0,'DisplayName','Unmasked flux');
    if any(masked_ind)
        plot(ax,x(masked_ind),flux(masked_ind),'x','Color',[0.55 0.55 0.55], ...
            'MarkerSize',5,'DisplayName','Masked pixels');
    end

    % Show the posterior median and saved MAP fit as separate comparison curves.
    plot(ax,x(plot_ind),posterior_median(plot_ind),'-','Color',[0.78 0.20 0.05], ...
        'LineWidth',1.6,'DisplayName','Posterior median fit');
    % Show the saved maximum-a-posteriori fit as a strong comparison line.
    plot(ax,x(plot_ind),map_model(plot_ind),'-','Color',[0.15 0.15 0.15], ...
        'LineWidth',1.8,'DisplayName','MAP fit');

    % Label and save the figure.
    xlabel(ax,'Observed wavelength / 1548.195 - 1');
    ylabel(ax,'Continuum-normalized flux');
    title(ax,title_text,'Interpreter','none');
    xlim(ax,[min(x(plot_ind)),max(x(plot_ind))]);
    legend(ax,'Location','best');
    grid(ax,'on');
    exportgraphics(fig,output_file,'Resolution',250);
end
