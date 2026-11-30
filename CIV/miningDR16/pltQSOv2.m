function y = pltQSOv2(this_flux, this_wavelengths, c4_muL2, ttl, fid)
%PLTQSOV2 Plot the observed flux and fitted C IV doublet model.
%   All input vectors must correspond to the same surviving pixels.

    civ_1548_wavelength = 1548.1949462890625;
    this_z_c4 = this_wavelengths / civ_1548_wavelength - 1;

    fig = figure('Visible', 'off');
    figure_cleanup = onCleanup(@() close(fig));

    ax = axes(fig);

    p_flux = stairs(ax, this_z_c4, this_flux);
    p_flux.LineWidth = 0.5;
    p_flux.Color = [0.3010 0.7450 0.9330 0.8];

    hold(ax, 'on');

    p_model = plot(ax, this_z_c4, c4_muL2);
    p_model.Color = [0.8500 0.3250 0.0980 0.6];
    p_model.LineWidth = 1.5;

    legend(ax, {'Flux', 'M$_D$'}, 'Interpreter', 'latex');
    xlabel(ax, '$\lambda/1548\,\mathrm{\AA} - 1$', ...
        'Interpreter', 'latex');
    ylabel(ax, 'Normalised Flux');
    title(ax, ttl, 'FontSize', 7);
    xlim(ax, [min(this_z_c4), max(this_z_c4)]);

    exportgraphics(fig, fid, 'Resolution', 800);
    y = [];
end