function write_spice_subcircuit_s_controlled_source(nports,z0,poles,residues,proportional_coeff, constant_coeff, ...
    file,fitted_model_name)

%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: Creates an equivalent N-port SPICE subcircuit based on its vector fitted S parameter responses.
%%%                 this model is controlled source and model is matrix.
%%% Parameters:
%%% Input parameters:
%%%     nports              ----    Port num of model.
%%%     z0                  ----    Reference impedance of model.
%%%     poles               ----    The poles of model.
%%%     residues            ----    The residue of model.
%%%     proportional_coeff  ----    The proportional of model.
%%%     constant_coeff      ----    The constant of model.
%%%     file                ----    The spice file path and filename.
%%%     fitted_model_name   ----     Name of the resulting model, default "s_equivalent".
%%%%%%%%%%%%%%%%%%

if nargin < 3
    fitted_model_name = "s_equivalent";
end

% counter for subcircuits for the equivalent admittances
subckt_count = 0;

% provides a unique SPICE subcircuit identifier (X1, X2, X3, ...)
    function id = get_new_subckt_identifier()
        subckt_count = subckt_count + 1;
        id = sprintf('X%d', subckt_count);
    end


f = fopen(file, 'w');
if f == -1
    error('Could not open file %s for writing.', file);
end

% write title line
fprintf(f, '* EQUIVALENT CIRCUIT FOR VECTOR FITTED S-MATRIX\n');
fprintf(f, '*\n');

% define the complete equivalent circuit as a subcircuit with one input node per port
% those port nodes are labeled p1, p2, p3, ...
% all ports share a common node for ground reference (node 0)
str_input_nodes = '';
for n = 1:nports
    str_input_nodes = [str_input_nodes, sprintf('p%d ', n)]; %#ok<AGROW>
end

fprintf(f, '.SUBCKT %s %s\n', fitted_model_name, str_input_nodes);

for n = 1:nports
    fprintf(f, '*\n');
    fprintf(f, '* port %d\n', n);
    % add port reference impedance z0 (has to be resistive, no imaginary part)
    fprintf(f, 'R%d a%d 0 %s\n', n, n, num2str(real(z0)));

    % add dummy voltage sources (V=0) to measure the input current
    fprintf(f, 'V%d p%d a%d 0\n', n, n, n);

    % CCVS and VCVS driving the transfer admittances with a = V/2/sqrt(Z0) + I/2*sqrt(Z0)
    % In
    fprintf(f, 'H%d nt%d nts%d V%d %s\n', n, n, n, n, num2str(real(z0)));
    % Vn
    fprintf(f, 'E%d nts%d 0 p%d 0 %d\n', n, n, n, 1);

    for j = 1:nports
        fprintf(f, '* transfer network for s%d%d\n', n, j);

        % stacking order in VectorFitting class variables:
        % s11, s12, s13, ..., s21, s22, s23, ...
        i_response = (n - 1) * nports + j;

        % add CCCS to generate the scattered current I_nj at port n
        % control current is measured by the dummy voltage source at the transfer network Y_nj
        % the scattered current is injected into the port (source positive connected to ground)
        fprintf(f, 'F%d%d 0 a%d V%d%d %s\n', n, j, n, n, j, ...
            formatter(1 / real(z0)));
        fprintf(f, 'F%d%d_inv a%d 0 V%d%d_inv %s\n', n, j, n, n, j, ...
            formatter(1 / real(z0)));

        % add dummy voltage source (V=0) in series with Y_nj to measure current through transfer admittance
        fprintf(f, 'V%d%d nt%d nt%d%d 0\n', n, j, j, n, j);
        fprintf(f, 'V%d%d_inv nt%d nt%d%d_inv 0\n', n, j, j, n, j);

        % add corresponding transfer admittance Y_nj, which is modulating the control current
        % the transfer admittance is a parallel circuit (sum) of individual admittances
        fprintf(f, '* transfer admittances for S%d%d\n', n, j);

        % start with proportional and constant term of the model
        % H(s) = d + s * e  model
        % Y(s) = G + s * C  equivalent admittance
        g = 0;
        if ~isempty(constant_coeff)
            g = constant_coeff(i_response);
        end
        
        c = 0;
        if ~isempty(proportional_coeff)
            c = proportional_coeff(i_response);
        end
        

        % add R for constant term
        if g < 0
            fprintf(f, 'R%d%d nt%d%d_inv 0 %s\n', n, j, n, j, formatter(abs(1 / g)));
        elseif g > 0
            fprintf(f, 'R%d%d nt%d%d 0 %s\n', n, j, n, j, formatter(1 / g));
        end

        % add C for proportional term
        if c < 0
            fprintf(f, 'C%d%d nt%d%d_inv 0 %s\n', n, j, n, j, formatter(abs(c)));
        elseif c > 0
            fprintf(f, 'C%d%d nt%d%d 0 %s\n', n, j, n, j, formatter(c));
        end

        if iscell(poles)
            % add pairs of poles and residues
            for i_pole = 1:length(poles{i_response,1})
                pole = poles{i_response, 1}(i_pole);
                residue = residues{i_response, 1}(i_pole);
                % for i_pole = 1:length(poles)
                %     pole = poles(i_pole);
                %     residue = residues(i_response, i_pole);
                node = [get_new_subckt_identifier(), sprintf(' nt%d%d', n, j)];

                if real(residue) < 0.0
                    % multiplication with -1 required, otherwise the values for RLC would be negative
                    % this gets compensated by inverting the transfer current direction for this subcircuit
                    residue = -1 * residue;
                    node = [node, '_inv']; %#ok<AGROW>
                end

                if imag(pole) == 0.0
                    % real pole; add rl_admittance
                    l_val = 1 / real(residue);
                    r_val = -1 * real(pole) / real(residue);

                    if isinf(l_val) || isinf(r_val)
                        continue;
                    end

                    fprintf(f, '%s 0 rl_admittance res=%s ind=%s\n', node, formatter(r_val), formatter(l_val));
                else
                    % complex pole of a conjugate pair; add rcl_vccs_admittance
                    l_val = 1 / (2 * real(residue));
                    b = -2 * (real(residue) * real(pole) + imag(residue) * imag(pole));
                    r_val = -1 * real(pole) / real(residue);
                    c_val = 2 * real(residue) / (abs(pole) ^ 2);

                    if isinf(l_val) || isinf(r_val) || isinf(c_val)
                        continue;
                    end

                    gm_add = b * l_val * c_val;
                    if gm_add < 0
                        m = -1;
                    else
                        m = 1;
                    end
                    fprintf(f, '%s 0 rcl_vccs_admittance res=%s cap=%s ind=%s gm=%s mult=%d\n', ...
                        node, ...
                        formatter(r_val), ...
                        formatter(c_val), ...
                        formatter(l_val), ...
                        formatter(abs(gm_add)), ...
                        int32(m));
                end
            end

        else
            % add pairs of poles and residues

            for i_pole = 1:length(poles)
                pole = poles(i_pole);
                residue = residues(i_response, i_pole);
                node = [get_new_subckt_identifier(), sprintf(' nt%d%d', n, j)];

                if real(residue) < 0.0
                    % multiplication with -1 required, otherwise the values for RLC would be negative
                    % this gets compensated by inverting the transfer current direction for this subcircuit
                    residue = -1 * residue;
                    node = [node, '_inv']; %#ok<AGROW>
                end

                if imag(pole) == 0.0
                    % real pole; add rl_admittance
                    l_val = 1 / real(residue);
                    r_val = -1 * real(pole) / real(residue);

                    if isinf(l_val) || isinf(r_val)
                        continue;
                    end

                    fprintf(f, '%s 0 rl_admittance res=%s ind=%s\n', node, formatter(r_val), formatter(l_val));
                else
                    % complex pole of a conjugate pair; add rcl_vccs_admittance
                    l_val = 1 / (2 * real(residue));
                    b = -2 * (real(residue) * real(pole) + imag(residue) * imag(pole));
                    r_val = -1 * real(pole) / real(residue);
                    c_val = 2 * real(residue) / (abs(pole) ^ 2);

                    if isinf(l_val) || isinf(r_val) || isinf(c_val)
                        continue;
                    end

                    gm_add = b * l_val * c_val;
                    if gm_add < 0
                        m = -1;
                    else
                        m = 1;
                    end
                    fprintf(f, '%s 0 rcl_vccs_admittance res=%s cap=%s ind=%s gm=%s mult=%d\n', ...
                        node, ...
                        formatter(r_val), ...
                        formatter(c_val), ...
                        formatter(l_val), ...
                        formatter(abs(gm_add)), ...
                        int32(m));
                end
            end

        end
        
    end
end

fprintf(f, '.ENDS %s\n', fitted_model_name);

fprintf(f, '*\n');

% subcircuit for an active RCL+VCCS equivalent admittance Y(s) of a complex-conjugate pole-residue pair H(s)
% Residue: c = c' + j * c"
% Pole: p = p' + j * p"
% H(s)  = c / (s - p) + conj(c) / (s - conj(p))
%       = (2 * c' * s - 2 * (c'p' + c"p")) / (s ** 2 - 2 * p' * s + |p| ** 2)
% Y(S)  = (1 / L * s + b) / (s ** 2 + R / L * s + 1 / (L * C))
fprintf(f, '.SUBCKT rcl_vccs_admittance n_pos n_neg res=1k cap=1n ind=100p gm=1m mult=1\n');
fprintf(f, 'L1 n_pos 1 ind\n');
fprintf(f, 'C1 1 2 cap\n');
fprintf(f, 'R1 2 n_neg res\n');
fprintf(f, 'G1 n_pos n_neg 1 2 gm * mult\n');
fprintf(f, '.ENDS rcl_vccs_admittance\n');

fprintf(f, '*\n');

% subcircuit for a passive RL equivalent admittance Y(s) of a real pole-residue pair H(s)
% H(s) = c / (s - p)
% Y(s) = 1 / L / (s + s * R / L)
fprintf(f, '.SUBCKT rl_admittance n_pos n_neg res=1k ind=100p\n');
fprintf(f, 'L1 n_pos 1 ind\n');
fprintf(f, 'R1 1 n_neg res\n');
fprintf(f, '.ENDS rl_admittance\n');

fclose(f);
end

function str = formatter(val)
% Local helper to mimic Matplotlib's EngFormatter with scikit-rf specific tweaks
if val == 0
    str = '0';
    return;
end

% Engineering prefixes mapping
% SPICE uses 'meg' for 10^6 because it is case-insensitive ('m' is milli)
exp_map = [-15, -12, -9, -6, -3, 0, 3, 6, 9, 12];
prefix_map = {'f', 'p', 'n', 'u', 'm', '', 'k', 'meg', 'g', 't'};

exponent = floor(log10(abs(val)) / 3) * 3;
mantissa = val / (10^exponent);

idx = find(exp_map == exponent, 1);
if ~isempty(idx)
    str = sprintf('%.3f%s', mantissa, prefix_map{idx});
else
    str = sprintf('%.3e', val);
end
end

