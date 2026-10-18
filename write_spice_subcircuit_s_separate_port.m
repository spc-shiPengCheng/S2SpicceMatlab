


function write_spice_subcircuit_s_separate_port(nports,z0,poles,residues,proportional_coeff, constant_coeff, file,fitted_model_name, create_reference_pins)
% write_spice_subcircuit_s Creates an equivalent N-port subcircuit based on its vector fitted scattering (S) parameter responses
%
% Parameters
% ----------
% file : string
%     Path and filename including file extension (usually .sp) for the subcircuit file.
%
% fitted_model_name : string (optional)
%     Name of the resulting subcircuit, default "s_equivalent"
%
% create_reference_pins : logical (optional)
%     If set to true, the synthesized subcircuit will have N pin-pairs:
%     p1 p1_ref p2 p2_ref ... pN pN_ref
%
%     If set to false, the synthesized subcircuit will have N pins
%     p1 p2 ... pN
%     In this case, the reference nodes will be internally connected
%     to the global ground net 0.
%
%     The default is false

% Handle optional arguments
if nargin < 3
    fitted_model_name = "s_equivalent";
end
if nargin < 4
    create_reference_pins = false;
end

if any(proportional_coeff(:))
    build_e = true;
else
    build_e = false;
end

fid = fopen(file, 'w');
if fid == -1
    error('Could not open file %s for writing.', file);
end

% write title line
fprintf(fid, '* EQUIVALENT CIRCUIT FOR VECTOR FITTED S-MATRIX\n');
fprintf(fid, '*\n');

% Create subcircuit pin string and reference nodes
if create_reference_pins
    node_list = cell(1, nports);
    for x = 0:(nports - 1)
        node_list{x+1} = sprintf('p%d p%d_ref', x + 1, x + 1);
    end
    str_input_nodes = strjoin(node_list, ' ');
else
    node_list = cell(1, nports);
    for x = 0:(nports - 1)
        node_list{x+1} = sprintf('p%d', x + 1);
    end
    str_input_nodes = strjoin(node_list, ' ');
end

fprintf(fid, '.SUBCKT %s %s\n', fitted_model_name, str_input_nodes);

for i = 0:(nports - 1)
    fprintf(fid, '*\n');
    fprintf(fid, '* Port network for port %d\n', i + 1);

    if create_reference_pins
        node_ref_i = sprintf('p%d_ref', i + 1);
    else
        node_ref_i = '0';
    end

    % reference impedance (real, i.e. resistance) of port i
    z0_i = real(z0);

    % transfer gain of the controlled current sources representing the incident power wave a_i at port i
    %
    % the gain values result from the definition of the incident power wave:
    % a_i = 1 / 2 / sqrt(Z0_i) * (V_i + Z0_i * I_i) = 1 / 2 / sqrt(Z0_i) * V_i + sqrt(Z0_i) / 2 * I_i
    gain_vccs_a_i = 1 / 2 / sqrt(z0_i);
    gain_cccs_a_i = sqrt(z0_i) / 2;

    % transfer gain of the controlled current source representing the reflected power wave b_i at port i
    %
    % the gain values result from the definition of the reflected power wave:
    % b_i = 1 / 2 / sqrt(Z0_i) * (V_i - Z0_i * I_i)
    %
    % depending on the circuit topology used for the equivalent port network, this can be implemented
    % with either controlled current and/or controlled voltage sources. in case of the Norton current
    % source used in this implementation, the reflected power wave relates to the source current as:
    % b_i = sqrt(Z0_i) / 2 * I_b_i <==> I_b_i = 2 / sqrt(Z0_i) * b_i
    gain_b_i = 2 / sqrt(z0_i);

    % dummy voltage source (v = 0) for port current sensing (I_i)
    fprintf(fid, 'V%d p%d s%d 0\n', i + 1, i + 1, i + 1);

    % adding port reference resistor Ri = Z0_i
    fprintf(fid, 'R%d s%d %s %g\n', i + 1, i + 1, node_ref_i, z0_i);

    % transfer of states and inputs from port j to input/output network of port i
    for j = 0:(nports - 1)
        if create_reference_pins
            node_ref_j = sprintf('p%d_ref', j + 1);
        else
            node_ref_j = '0';
        end

        % reference impedance (real, i.e. resistance) of port i
        z0_j = real(z0);

        % Stacking order in VectorFitting class variables:
        % s11, s12, s13, ..., s21, s22, s23, ...
        idx_S_i_j = i * nports + j + 1;

        % VCCS and CCCS adding their currents to represent the incident wave a_j
        gain_vccs_a_j = 1 / 2 / sqrt(z0_j);
        gain_cccs_a_j = sqrt(z0_j) / 2;

        d = 0;
        if ~isempty(constant_coeff)
            d = constant_coeff(idx_S_i_j);
        end
        
        if build_e
            e = proportional_coeff(idx_S_i_j);
        end

        if d ~= 0.0
            % avoid zero-valued coefficients (in case of fit_constant=False)

            % input a_j is scaled by constant term d_i_j and by current gain for b_i
            g_ij = gain_b_i * d * gain_vccs_a_j;
            f_ij = gain_b_i * d * gain_cccs_a_j;
            fprintf(fid, 'Gd%d_%d %s s%d p%d %s %g\n', i + 1, j + 1, node_ref_i, i + 1, j + 1, node_ref_j, g_ij);
            fprintf(fid, 'Fd%d_%d %s s%d V%d %g\n', i + 1, j + 1, node_ref_i, i + 1, j + 1, f_ij);
        end

        if build_e && e ~= 0.0
            % avoid zero-valued coefficients (in case of fit_proportional=False)
            % proportional coefficients require an extra node for the differentiation using an inductor
            % [Y(s) ~ s * E * U(s)]

            % differentiated input a_j is scaled by proportional term e_i_j and by current gain for b_i
            g_ij = gain_b_i * e;
            fprintf(fid, 'Ge%d_%d %s s%d e%d 0 %g\n', i + 1, j + 1, node_ref_i, i + 1, j + 1, g_ij);
        end

        % each residue rk_i_j at port i is multiplied by its respective state signal xk_j
        for k = 0:(length(poles{idx_S_i_j, 1}) - 1)
            pole = poles{idx_S_i_j, 1}(k + 1);
            residue = residues{idx_S_i_j, 1}(k + 1);
            g_re = gain_b_i * real(residue);
            g_im = gain_b_i * imag(residue);

            if imag(pole) == 0.0
                % Real pole/residue pair; represented by one state
                xkj = sprintf('x%d_a%d', k + 1, j + 1);
                fprintf(fid, 'Gr%d_%d_%d %s s%d %s 0 %g\n', k + 1, i + 1, j + 1, node_ref_i, i + 1, xkj, g_re);
            else
                % Complex-conjugate pole/residue pair; represented by two states
                % real part at x_{k + 1}_re_{j + 1}
                % imaginary part at x_{k + 1}_im_{j + 1}
                xk_re_j = sprintf('x%d_re_a%d', k + 1, j + 1);
                xk_im_j = sprintf('x%d_im_a%d', k + 1, j + 1);
                fprintf(fid, 'Gr%d_re_%d_%d %s s%d %s 0 %g\n', k + 1, i + 1, j + 1, node_ref_i, i + 1, xk_re_j, g_re);
                fprintf(fid, 'Gr%d_im_%d_%d %s s%d %s 0 %g\n', k + 1, i + 1, j + 1, node_ref_i, i + 1, xk_im_j, g_im);
            end
        end
    end

    % create state networks driven by this port i (input variable u = a_i)
    fprintf(fid, '*\n');
    fprintf(fid, '* State networks driven by port %d\n', i + 1);
    for k = 0:(length(poles{idx_S_i_j, 1}) - 1)
        pole = poles{idx_S_i_j, 1}(k + 1);
        pole_re = real(pole);
        pole_im = imag(pole);

        % Transfer of input (a_i) to state networks (node xk_i) using VCCS and CCCS
        if pole_im == 0.0
            % Real pole; represented by one state, input a_i is scaled by b = 1
            xki = sprintf('x%d_a%d', k + 1, i + 1);
            fprintf(fid, 'Cx%d_a%d %s 0 1.0\n', k + 1, i + 1, xki);  % 1F capacitor makes math easy
            fprintf(fid, 'Gx%d_a%d 0 %s p%d %s %g\n', k + 1, i + 1, xki, i + 1, node_ref_i, 1 * gain_vccs_a_i);
            fprintf(fid, 'Fx%d_a%d 0 %s V%d %g\n', k + 1, i + 1, xki, i + 1, 1 * gain_cccs_a_i);
            fprintf(fid, 'Rp%d_a%d 0 %s %g\n', k + 1, i + 1, xki, -1 / pole_re);
        else
            % Complex pole of a conjugate pair; represented by two states
            % real part at x_{k + 1}_re_{i + 1}, input a_i is scaled by b = 2
            xk_re_i = sprintf('x%d_re_a%d', k + 1, i + 1);
            xk_im_i = sprintf('x%d_im_a%d', k + 1, i + 1);
            fprintf(fid, 'Cx%d_re_a%d %s 0 1.0\n', k + 1, i + 1, xk_re_i);  % 1F capacitor makes math easy
            fprintf(fid, 'Gx%d_re_a%d 0 %s p%d %s %g\n', k + 1, i + 1, xk_re_i, i + 1, node_ref_i, 2 * gain_vccs_a_i);
            fprintf(fid, 'Fx%d_re_a%d 0 %s V%d %g\n', k + 1, i + 1, xk_re_i, i + 1, 2 * gain_cccs_a_i);
            fprintf(fid, 'Rp%d_re_re_a%d 0 %s %g\n', k + 1, i + 1, xk_re_i, -1 / pole_re);
            fprintf(fid, 'Gp%d_re_im_a%d 0 %s %s 0 %g\n', k + 1, i + 1, xk_re_i, xk_im_i, pole_im);

            % imaginary part at x_{k + 1}_im_{i + 1}, input a_i is inactive (b = 0)
            fprintf(fid, 'Cx%d_im_a%d %s 0 1.0\n', k + 1, i + 1, xk_im_i);  % 1F capacitor makes math easy
            fprintf(fid, 'Gp%d_im_re_a%d 0 %s %s 0 %g\n', k + 1, i + 1, xk_im_i, xk_re_i, -1 * pole_im);
            fprintf(fid, 'Rp%d_im_im_a%d 0 %s %g\n', k + 1, i + 1, xk_im_i, -1 / pole_re);
        end
    end

    % create differentiation network for this port i (input variable u = a_i)
    if build_e
        fprintf(fid, '*\n');
        fprintf(fid, '* Network with derivative of input a_%d for proportional term\n', i + 1);
        % voltage on node 'e{i + 1}' to gnd (0) represents time-derivative of input a_i for terms e_j_i
        fprintf(fid, 'Le%d e%d 0 1.0\n', i + 1, i + 1);  % 1H inductor makes math easy
        fprintf(fid, 'Ge%d 0 e%d p%d %s %g\n', i + 1, i + 1, i + 1, node_ref_i, gain_vccs_a_i);
        fprintf(fid, 'Fe%d 0 e%d V%d %g\n', i + 1, i + 1, i + 1, gain_cccs_a_i);
    end
end

fprintf(fid, '.ENDS %s\n', fitted_model_name);
fclose(fid);
end
