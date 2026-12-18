function x_out = simTanks(u, x)
    Ts = 1;
    % Integrate with smaller internal step
    tspan = 0:0.01:Ts;

    % Avoid negative levels
    x = max(x, 1e-6);
    [~, xsim] = ode45(@(t,x) tank_dynamics(t, x, u), tspan, x);

    % Return state at next sample
    x_out = xsim(end, :)';
    function dx = tank_dynamics(~, x, u_now)
        % States
        x1 = max(x(1), 1e-6);
        x2 = max(x(2), 1e-6);

        % Nonlinear parameters
        theta1 = 1/sqrt(x1);
        theta2 = 1/sqrt(x2);

        % System matrices
        A = [-0.9040*theta1, 0; 0.9040*theta1, -0.508*theta2 ];

        B = [0.258; 0];

        % Dynamics
        dx = A*x + B*u_now;
    end
end
