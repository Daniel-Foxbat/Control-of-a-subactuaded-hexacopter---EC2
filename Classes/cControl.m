classdef cControl
    
    properties
    
        % Control parameters
        
        K1              % prop gain position control
        K2              % deriv gain position control
        K3              % prop gain attitude control
        K4              % deriv gain attitude control
        J               % inertia matrix
        m               % mass
        g               % gravity
        n_r             % number of rotors
        l               % arm
        delta           % frontal half angle
        k_f             % force coefficient
        k_m
        k               % kt/kf
        G
        Ginv            % inverse of control alloc matrix   
        tau             % time const ref filter v_/wz_
        Ts              % sampling time
        alpha           % coeff ref filter v_/wz_
        
        % External variables
        
        r                % position 
        v                % velocity 
        D                % attitude matrix 
        w                % angular velocity 
        r_               % position command 
        v_               % velocity command
        a_               % comando de aceleração
        p_               % heading command 
        q                % quaternion

        Ji
        eta
        w_c
        omega_max
        omega_min
        f_max
        f_min
        

        % Internal variable

        D_               % attitude matrix command 
        D_til               % attitude error (3D representation)
        f_               % thrust commands
        taub_              % torque command in SB 
        fg_              % force command in SG 
        nG_              % normal direction command 
        tau_max
        
        % Symbols
        
        e3               % (0,0,1)
        e2               % (0,1,0)
        e1               % (1,0,0)
   
    end
    
    methods
        % Função Construtora
        function obj = cControl (sControl)            
            % Initialization
            obj.K1      = sControl.K1;
            obj.K2      = sControl.K2;
            obj.K3      = sControl.K3;
            obj.K4      = sControl.K4;
            
            obj.J       = sControl.J;
            
            obj.m       = sControl.m;
            obj.g       = sControl.g;
            obj.l       = sControl.l;
            obj.tau_max = sControl.tau_max;
            obj.delta   = sControl.delta;
            obj.k_f     = sControl.k_f;
            obj.k       = sControl.k;
            obj.k_m     = sControl.k_m;
            obj.Ts      = 0.001;
                    
            obj.n_r = 6;
            obj.f_ = 0;
            obj.nG_ = [0;0;1];
            obj.taub_ = zeros(3,1);
            obj.fg_ = zeros(3,1); 
            obj.D_ = zeros(3,3);
                                
            % Pre-computation
            obj.omega_max = obj.k_m;
            obj.omega_min = 0;
            obj.f_max = obj.k_f*(obj.omega_max)^2;
            obj.f_min = obj.k_f*(obj.omega_min)^2;
            obj.Ji = inv(obj.J);
            obj.e3 = [0;0;1];
            obj.e2 = [0;1;0];
            obj.e1 = [1;0;0];
            obj.eta = [0;0;0;0;0;0];
            obj.w_c = [0;0;0;0;0;0];
            obj.q = [0;0;0;1];
            obj.D = q2D(obj.q);

            
            angulos = [obj.delta, pi/2, pi-obj.delta, pi + obj.delta, -pi/2, -obj.delta];
            direcao_torque = [-1, 1, -1, 1, -1, 1];

            obj.G = zeros(4,6);
            for i = 1:6
                obj.G(1,i) = 1;                                    
                obj.G(2,i) = obj.l * sin(angulos(i));             
                obj.G(3,i) = -obj.l * cos(angulos(i));            
                obj.G(4,i) = obj.k * direcao_torque(i);           
            end

            obj.Ginv = pinv(obj.G);            
                
        end
        
        % Controle de Posição        
        function obj = position_controler(obj)          
            % Control law ifself 
            obj.fg_ = -obj.m*(-obj.g*obj.e3 - obj.a_ + obj.K1*(obj.r-obj.r_) + obj.K2*(obj.v-obj.v_) );
            %obj.fg_ = sat( obj.fg_, obj.Fmin, obj.Fmax );
           
            % Force magnitude and direction command
            obj.f_  = norm(obj.fg_);
            obj.nG_ = obj.fg_/obj.f_;
        end
        
        function obj = controle_de_atitude(obj)
            % Erro de rastreio de atitude (DCM)
            obj.D_til = obj.D*obj.D_'; % Cálculo do D_til
            % Erro de rastreio de atitude (Gibbs)
            p_til = D2g(obj.D_til); % Cálculo do vetor do vetor de Gibbs usando a fórmula do mapa
            % Erro de rastreio de velocidade angular
            w_til = obj.w;
            
            % Estados do controlador
            x1 = p_til;
            x2 = w_til;

            % Matriz de cinemática de atitude 
            P = 0.5*(x1*x1'+skew(x1)+eye(3));

            % Funções de estado
            f1 = P*x2;
            f2 = obj.Ji*skew(obj.J*x2)*x2;

            % Derivada de x1
            dx1 = f1;
            % Derivadas da função f1(x)
            df1_dx1 = 0.5*[(x1*obj.e1'+obj.e1*x1'+skew(obj.e1))*x2,...
                           (x1*obj.e2'+obj.e2*x1'+skew(obj.e2))*x2,...
                           (x1*obj.e3'+obj.e3*x1'+skew(obj.e3))*x2];
            df1_dx2 = P;
            % Componente proporcional-derivativa
            gamma = obj.K3*x1+obj.K4*dx1;
            % Sinal de controle/Comando de torque 
            B = obj.Ji;
            obj.taub_ = -inv(df1_dx2*B)*(df1_dx1*f1 + df1_dx2*f2 + gamma); 
            % Saturação do comando de torque
            for i = 1:3
                if obj.taub_(i) > obj.tau_max(i)
                    obj.taub_(i) = obj.tau_max(i);
                elseif obj.taub_(i) < -obj.tau_max(i)
                    obj.taub_(i) = -obj.tau_max(i);
                end
            end 
        end
              
        %Cálculo da matriz de atitude
        function obj = CCA(obj)
            % Convert from normal vector to phi-theta
            phi   = -atan2(obj.nG_(2),obj.nG_(3));
            theta =  asin(obj.nG_(1));
            psi   =  obj.p_;
            
            % Conversion to attitude matrix considering psi_      
            obj.D_ = a2D([phi theta psi]);
        end
                
        % Alocação de Controle
        function obj = AC(obj)                      
            % Thrust commands
            efforts = obj.Ginv*[obj.f_; obj.taub_];         
            % Saturação dos comandos de força de empuxo
            for i = 1:obj.n_r
                if efforts(i) > obj.f_max
                    efforts(i) = obj.f_max;
                elseif efforts(i) < obj.f_min
                    efforts(i) = obj.f_min;
                end
            end
            % Comando de velocidade dos rotores 
            for i = 1:obj.n_r
                obj.w_c(i) = sqrt(efforts(i)/obj.k_f);
                obj.eta(i) = obj.w_c(i)/obj.omega_max;
            end
            
        end
             
    end

end