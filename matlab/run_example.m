function run_example(output)
%RUN_EXAMPLE Compare finite differences for diffusion with relaxation.
%   RUN_EXAMPLE("results_matlab.csv") writes nodal values and an exact reference.

if nargin < 1
    output = "results_matlab.csv";
end

lengthX = 2.0;
cells = 20;
dt = 0.01;
diffusion = 0.18;
relaxation = 0.7;
equilibrium = 1.2;
steps = [40, 80];
thetas = [0, 1, 0.5];
coefficients = [-0.40, -0.24; 0.25, 0.14; 0.12, -0.07];

h = lengthX / cells;
nodes = cells + 1;
x = linspace(0, lengthX, nodes).';
frequencies = (0:2) * pi / lengthX;
basis = cos(x * frequencies);
initial = basis * coefficients;

onesVec = ones(nodes, 1);
laplacian = spdiags([onesVec, -2*onesVec, onesVec], -1:1, nodes, nodes);
laplacian(1, 2) = 2;
laplacian(end, end-1) = 2;
operator = diffusion / h^2 * laplacian - relaxation * speye(nodes);

computed = cell(1, numel(thetas));
for i = 1:numel(thetas)
    computed{i} = snapshots(operator, initial, dt, steps, thetas(i));
end

profiles = size(coefficients, 2);
rows = zeros(numel(steps) * profiles * nodes, 7);
for i = 1:numel(steps)
    time = steps(i) * dt;
    decay = exp(-(relaxation + diffusion * frequencies.^2) * time).';
    exact = basis * (decay .* coefficients);
    for profile = 1:profiles
        first = ((i - 1) * profiles + profile - 1) * nodes + 1;
        idx = first:first + nodes - 1;
        rows(idx, :) = [time * onesVec, profile * onesVec, x, equilibrium + ...
            [computed{1}(:, profile, i), computed{2}(:, profile, i), ...
             computed{3}(:, profile, i), exact(:, profile)]];
    end
end

columns = ["time", "profile", "x", "forward_euler", "backward_euler", ...
           "crank_nicolson", "exact"];
writetable(array2table(rows, VariableNames=columns), output);
fprintf("Wrote %s\n", output);
end


function saved = snapshots(operator, initial, dt, steps, theta)
% Advance the shifted variable, so the source vanishes from the time step.
eyeMatrix = speye(size(operator, 1));
right = eyeMatrix + (1 - theta) * dt * operator;
values = initial;
saved = zeros(size(values, 1), size(values, 2), numel(steps));
if theta ~= 0
    left = decomposition(eyeMatrix - theta * dt * operator);
end

for n = 1:max(steps)
    values = right * values;
    if theta ~= 0
        values = left \ values;
    end
    slot = find(steps == n, 1);
    if ~isempty(slot)
        saved(:, :, slot) = values;
    end
end
end
