function [init_cond, t, y] = currents()

    IP3 = 0.25;

    gkca = 500;    Kdkca = 0.4;  Ks = 200;
    Vp = 0.004;    Kp = 1.5;
    Ve = 0.24/5;   Ke = 0.21;
    k1 = 1/5;      b = 0.001;    K = 1;
    gamma = 20;
    kmenos = 0.02/5; kmas = 200/5;
    ni = 4; na = 3; KA = 0.4;

    gso = 0.2/5; Vvsoce = 64;
    Cm = 0.00314;

    gna = 172; gca = 35; gka = 28;
    gncx = 0.00015; Vncx = -20; Kncx = 1;

    Vka = -90; Vca = 80; VL = -66;
    gl = 2.5; Vna = 55;
    f = 0.01;

    y0 = [0.1475, 696.4314, 0.8329, -84.8082];
    tspan = [0 500];
    options = odeset('RelTol', 1e-8);

    [t, y] = ode23s(@odefun, tspan, y0, options);
    init_cond = y(end, :);

    ca_cyt = y(:, 1);
    ca_er = y(:, 2);
    voltage = y(:, 4);

    alphas_plot = 8 ./ (1 + exp(-0.072 .* (voltage - 5)));
    betas_plot = (0.1 .* (voltage + 8.9)) ./ (exp(0.2 .* (voltage + 8.9)) - 1);
    s_plot = alphas_plot ./ (alphas_plot + betas_plot);

    Ica = gca .* s_plot.^2 .* (voltage - Vca);
    Ikca = gkca .* (ca_cyt.^4 ./ (ca_cyt.^4 + Kdkca^4)) .* (voltage - Vka);
    Isocc = gso .* (Ks^4 ./ (Ks^4 + ca_er.^4)) .* (voltage - Vvsoce);

    fig = figure('Color', 'w', 'Units', 'normalized', ...
        'Position', [0.05 0.18 0.92 0.68]);
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'loose', 'Padding', 'compact');

    fs = 15;
    lw = 2.2;
    xt = 0:100:500;

    fmt = @(ax) set(ax, 'FontSize', fs, 'LineWidth', 1.2, 'Box', 'off');

    panel_label = @(ax, txt) text(ax, 0.02, 0.98, txt, ...
        'Units', 'normalized', 'FontSize', 18, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', ...
        'BackgroundColor', 'w', 'Margin', 2, 'EdgeColor', 'none');

    ax1 = nexttile(tl);
    plot(ax1, t, ca_cyt, '-', 'LineWidth', lw);
    ylabel(ax1, '[Ca^{2+}]_{cyt} (\muM)');
    xlim(ax1, tspan);
    xticks(ax1, xt);
    fmt(ax1);
    panel_label(ax1, 'a');

    ax2 = nexttile(tl);
    plot(ax2, t, ca_er, '-', 'LineWidth', lw);
    ylabel(ax2, '[Ca^{2+}]_{ER} (\muM)');
    ylim(ax2, [650, max(ca_er) + 20]);
    xlim(ax2, tspan);
    xticks(ax2, xt);
    fmt(ax2);
    panel_label(ax2, 'b');

    ax3 = nexttile(tl);
    plot(ax3, t, voltage, '-', 'LineWidth', lw);
    ylabel(ax3, 'V (mV)');
    xlim(ax3, tspan);
    xticks(ax3, xt);
    fmt(ax3);
    panel_label(ax3, 'c');

    ax4 = nexttile(tl);
    plot(ax4, t, Ikca, '-', 'LineWidth', lw);
    xlabel(ax4, 'Time (s)');
    ylabel(ax4, 'I_{KCa} (pA)');
    xlim(ax4, tspan);
    xticks(ax4, xt);
    fmt(ax4);
    panel_label(ax4, 'd');

    ax5 = nexttile(tl);
    plot(ax5, t, Isocc, '-', 'LineWidth', lw);
    xlabel(ax5, 'Time (s)');
    ylabel(ax5, 'I_{SOCE} (pA)');
    xlim(ax5, tspan);
    xticks(ax5, xt);
    fmt(ax5);
    panel_label(ax5, 'e');

    ax6 = nexttile(tl);
    plot(ax6, t, Ica, '-', 'LineWidth', lw);
    xlabel(ax6, 'Time (s)');
    ylabel(ax6, 'I_{Ca} (pA)');
    xlim(ax6, tspan);
    xticks(ax6, xt);
    fmt(ax6);
    panel_label(ax6, 'f');

    linkaxes([ax1 ax2 ax3 ax4 ax5 ax6], 'x');

    function dydt = odefun(~, yvec)
        ca = yvec(1);
        cer = yvec(2);
        ri = yvec(3);
        V = yvec(4);

        Ra = (1-ri) * (IP3/(K+IP3)) * (ca^na/(KA^na + ca^na));
        Jrel = k1 * (b + Ra) * (cer - ca);
        Jserca = Ve * (ca^2/(Ke^2 + ca^2));
        Jpmca = Vp * (ca^2/(Kp^2 + ca^2));

        Isocc_local = gso * (Ks^4/(Ks^4 + cer^4)) * (V - Vvsoce);
        Jsocc = Isocc_local / 1.01;

        alpham = 7.5 * exp(0.081*(V+39));
        betam = 7.5 * exp(-0.066*(V+39));
        m = alpham/(alpham + betam);

        alphah = 0.6 * exp(-0.089*(V+50));
        betah = 0.6 * exp(0.089*(V+50));
        h = alphah/(alphah + betah);

        Ina = gna * m^3 * h * (V - Vna);

        alphan = 0.85 * exp(0.073*(V+38));
        betan = 0.85 * exp(-0.018*(V+38));
        n = alphan/(alphan + betan);

        Ika = gka * n^4 * (V - Vka);

        alphas = 8/(1 + exp(-0.072*(V-5)));
        betas = (0.1*(V+8.9))/(exp(0.2*(V+8.9)) - 1);
        s = alphas/(alphas + betas);

        Ica_local = gca * s^2 * (V - Vca);
        Ikca_local = gkca * (ca^4/(ca^4 + Kdkca^4)) * (V - Vka);
        Incx = gncx * (ca^2/(Kncx^2 + ca^2)) * (V - Vncx);
        IL = gl * (V - VL);

        dca_dt = (1/gamma)*Jrel - Jserca - Jpmca + (2*Incx)/1.01 ...
            + f * (-Ica_local/1.01 - Jsocc);
        dcer_dt = gamma*Jserca - Jrel;
        dri_dt = kmas*((1-ri)*(ca^ni/(1 + (ca/KA)^na))) - kmenos*ri;
        dV_dt = (-Ina - Ika - Ica_local - Ikca_local - Incx - IL - Isocc_local)/Cm;

        dydt = [dca_dt; dcer_dt; dri_dt; dV_dt];
    end
end