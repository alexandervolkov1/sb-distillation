(ns sb-distillation.solver
  (:require
   [sb-distillation.cpim.model :as cpim]
   [sb-distillation.dgm.model :as dgm]
   [sb-distillation.numerics.ode :as ode]
   [sb-distillation.numerics.root :as root]
   [sb-distillation.physics.common :as physics]
   [sb-distillation.physics.thermodynamics :as thermo]))

(defn- finite-number?
  "Return true if x is a finite number
  representable as a double."
  [x]
  (and (number? x)
       (Double/isFinite (double x))))

(defn- valid-si-value? [value allow-zero?]
  (and (number? value)
       (if (pos? value)
         (let [x (double value)]
           (and (> x 0.0) (Double/isFinite x)))
         (and allow-zero? (zero? value)))))

(defn valid-pressure-state?
  "Check physical admissibility of the pressure
  state [p_1 p_2], with pressures in Pa.
  The partial pressures must be finite and retain their signs in
  double precision, and their sum must be finite.
  Requires p_1 >= 0 and p_2 > 0."
  [state]
  (and (sequential? state)
       (= 2 (count state))
       (let [[p1 p2] state]
         (and (valid-si-value? p1 true)
              (valid-si-value? p2 false)
              (Double/isFinite
               (+ (double p1) (double p2)))))))

(defn cross-sectional-area
  "S - Tube cross-sectional area in m^2.
  Inner diameter in m."
  [diameter]
  (/ (* Math/PI diameter diameter) 4.0))

(defn hydrogen-throughput
  "Q_2 - Hydrogen throughput in Pa*m^3/s
  under the reference-condition convention.
  Reference pressure in Pa,
  reference volumetric flow in m^3/s."
  [ref-pressure ref-volumetric-flow]
  (* ref-pressure ref-volumetric-flow))

(defn- reference-rt
  "R T_ref - Reference molar thermal energy in J/mol.
  Reference temperature in K."
  [{:keys [gas-const]} ref-temp]
  (* gas-const ref-temp))

(defn hydrogen-molar-flow
  "n_dot_2 - Hydrogen molar flow in mol/s.
  Throughput in Pa*m^3/s,
  reference temperature in K."
  [params throughput ref-temp]
  (/ throughput (reference-rt params ref-temp)))

(defn hydrogen-molar-flux
  "N_2 - Hydrogen molar flux in mol/(m^2*s).
  Molar flow in mol/s, inner diameter in m."
  [molar-flow diameter]
  (/ molar-flow (cross-sectional-area diameter)))

(defn trap-pressure-drop
  "Delta p_trap - Hydrogen pressure drop
  across the trap in Pa.
  Throughput in Pa*m^3/s, conductance in m^3/s.
  Both must use the same reference conditions."
  [throughput trap-conductance]
  (/ throughput trap-conductance))

(defn outlet-hydrogen-pressure
  "p_2(L) - Hydrogen partial pressure
  at the tube outlet in Pa.
  Gauge pressure and trap pressure drop in Pa."
  [gauge-pressure pressure-drop]
  (+ gauge-pressure pressure-drop))

(defn outlet-total-pressure
  "p(L) - Total outlet pressure in Pa from the prepared partial pressures in Pa."
  [{[p1 p2] :outlet-state}]
  (+ p1 p2))

(defn- normalize-inputs [inputs positive-keys nonnegative-keys]
  (into {}
        (for [[keys allow-zero?] [[positive-keys false] [nonnegative-keys true]]
              parameter keys
              :let [value (get inputs parameter)]]
          (if (valid-si-value? value allow-zero?)
            [parameter (double value)]
            (throw (ex-info (str "Expected " (name parameter) " to be a "
                                 (if allow-zero? "nonnegative" "positive")
                                 " number that converts to a finite double without rounding a nonzero value to zero.")
                            {:parameter parameter :value value}))))))

(defn- checked-quantity [quantity value allow-zero?]
  (when-not (valid-si-value? value allow-zero?)
    (throw (ex-info (str "Expected a finite "
                         (if allow-zero? "nonnegative" "positive")
                         " computed value for " (name quantity) ".")
                    {:quantity quantity :value value})))
  value)

(defn prepare-problem
  "Prepare constant coefficients and boundary conditions
  for the tube boundary-value problem.
  Supply p_1(L) as :sb4-outlet-pressure in Pa (default zero).
  Supply n_dot_2 as :hydrogen-molar-flow in mol/s or use the reference
  volumetric flow in m^3/s with reference pressure in Pa and temperature
  in K. Only the reference-volume path returns :hydrogen-throughput.
  Tube temperature is in K, geometry in m, and gauge and trap pressures
  in Pa. Zero is allowed for feeds, Sb4 outlet, gauge and trap pressures,
  and the Sutherland constant. The sum of gauge and trap pressure is positive.
  Signs are checked before conversion to double. Nonfinite conversions
  and nonzero inputs rounded to zero are rejected. Derived quantities
  must be positive and finite, with zero allowed for hydrogen flow
  quantities when the supplied feed is zero.
  ExceptionInfo identifies invalid inputs by :parameter and invalid
  computed values by :quantity."
  [params conditions]
  (let [molar-feed? (contains? conditions :hydrogen-molar-flow)
        {:keys [temp diameter length gauge-pressure trap-pressure-drop sb4-outlet-pressure]}
        (normalize-inputs (merge {:sb4-outlet-pressure 0.0} conditions)
                          [:temp :diameter :length]
                          [:gauge-pressure :trap-pressure-drop :sb4-outlet-pressure])
        {:keys [ref-pressure ref-temp ref-volumetric-flow hydrogen-molar-flow]}
        (if molar-feed?
          (normalize-inputs conditions [] [:hydrogen-molar-flow])
          (normalize-inputs conditions [:ref-pressure :ref-temp] [:ref-volumetric-flow]))
        params (normalize-inputs params
                                 [:gas-const :boltzmann-const :avogadro-const
                                  :sb4-molar-mass :h2-molar-mass
                                  :sb4-collision-diameter :h2-collision-diameter
                                  :h2-reference-viscosity :h2-reference-temp]
                                 [:h2-sutherland-constant])
        _ (when-not (> temp 152.352)
            (throw (ex-info "Temperature outside Antoine correlation domain."
                            {:parameter :temp :value (:temp conditions)})))
        area (checked-quantity :area (cross-sectional-area diameter) false)
        p1-in (checked-quantity :p1-in (thermo/sb-liquid-vapor-pressure temp) false)
        p2-out (checked-quantity :p2-out (outlet-hydrogen-pressure
                                         gauge-pressure trap-pressure-drop) false)
        outlet-state [sb4-outlet-pressure p2-out]
        _ (checked-quantity :outlet-pressure (outlet-total-pressure {:outlet-state outlet-state}) false)
        zero-feed? (zero? (if molar-feed? hydrogen-molar-flow ref-volumetric-flow))
        [molar-flow throughput]
        (if molar-feed?
          [hydrogen-molar-flow nil]
          (let [rt-ref (checked-quantity :rt-ref (reference-rt params ref-temp) false)
                throughput (checked-quantity :hydrogen-throughput
                                             (hydrogen-throughput ref-pressure ref-volumetric-flow)
                                             zero-feed?)]
            [(checked-quantity :hydrogen-molar-flow (/ throughput rt-ref) zero-feed?)
             throughput]))
        n2 (checked-quantity :n2 (/ molar-flow area) zero-feed?)
        coefficients (physics/prepare-coefficients
                      params temp diameter)]

    (cond-> {:temp        temp
     :diameter            diameter
     :length              length
     :area                area
     :sb4-molar-mass       (:sb4-molar-mass params)
     :hydrogen-molar-flow molar-flow
     :n2                  n2
     :p1-in               p1-in
     :outlet-state        outlet-state
     :coefficients        coefficients}
      throughput (assoc :hydrogen-throughput throughput))))

(defn integrate-trial
  "Integrate a trial pressure profile backward from z = L to z = 0.
  pressure-derivatives takes coefficients, p_1, p_2, N_1, and N_2,
  and returns [dp_1/dz dp_2/dz] in Pa/m for increasing z.
  N_1 is the trial Sb4 molar flux in mol/(m^2*s).
  Coordinates in m, pressures in Pa."
  ([pressure-derivatives problem n1]
   (integrate-trial pressure-derivatives problem n1 {}))

  ([pressure-derivatives
    {:keys [length
            coefficients
            n2
            outlet-state]}
    n1 options]

   (when-not (valid-si-value? n1 true)
     (throw
      (ex-info "Invalid trial Sb4 molar flux."
               {:n1 n1})))

   (let [n1 (double n1)
         rhs (fn [_z [p1 p2]]
               (pressure-derivatives coefficients p1 p2 n1 n2))]

     (assoc
      (ode/integrate
       rhs
       length
       0.0
       outlet-state
       (assoc options
              :valid-state? valid-pressure-state?))
      :n1 n1))))

(defn evaluate-trial
  "Evaluate a trial Sb4 molar flux N_1 in mol/(m^2*s).
  F(N_1) = p_1(0; N_1) - p_{1,sat}, in Pa.
  The residual is available only after successful
  integration to z = 0."
  ([pressure-derivatives problem n1]
   (evaluate-trial pressure-derivatives problem n1 {}))

  ([pressure-derivatives {:keys [p1-in] :as problem} n1 options]
   (let [{:keys [status state] :as trial}
         (integrate-trial pressure-derivatives problem n1 options)]

     (if (= status :success)
       (assoc trial
              :residual (- (first state) p1-in))
       trial))))

(defn molecular-flux-estimate
  "N_{1,mol} - Sb4 molar flux estimate
  in the free-molecular limit, in mol/(m^2*s).
  Used as the initial shooting bracket scale. Pressures in Pa, length in m."
  [{:keys [length p1-in coefficients] [p1-out] :outlet-state}]
  (let [{:keys [rt dk1]} coefficients
        pressure-rise (- p1-in p1-out)]
    ;; In a binary mixture the zero-flux trial determines the lower
    ;; residual sign. Retain a positive trial scale even with no pressure rise.
    (/ (* dk1 (if (pos? pressure-rise) pressure-rise p1-in))
       (* rt length))))

(defn find-shooting-bracket
  "Find a bracket for the shooting residual F(N_1).
  Start at zero flux and double the molecular estimate
  until a nonnegative residual is found.
  Failed integrations terminate the search.
  Fluxes in mol/(m^2*s), residuals in Pa.
  max-trials includes the initial zero-flux trial."
  ([pressure-derivatives problem]
   (find-shooting-bracket pressure-derivatives problem {} 32))

  ([pressure-derivatives problem ode-options max-trials]
   (when-not (and (integer? max-trials)
                  (>= max-trials 2))
     (throw
      (ex-info "Invalid bracket trial limit."
               {:max-trials max-trials})))

   (loop [lower (evaluate-trial pressure-derivatives problem 0.0 ode-options)
          upper-n1 (molecular-flux-estimate problem)
          trials 1]

     (cond
       (not= :success (:status lower))
       {:status :failed
        :reason :integration-failed
        :trial lower
        :trials trials}

       (not (finite-number? (:residual lower)))
       {:status :failed
        :reason :non-finite-residual
        :trial lower
        :trials trials}

       (not (neg? (:residual lower)))
       {:status :failed
        :reason :invalid-lower-residual
        :trial lower
        :trials trials}

       (>= trials max-trials)
       {:status :failed
        :reason :max-trials
        :lower-trial lower
        :trials trials}

       (not (and (finite-number? upper-n1)
                 (> upper-n1 (:n1 lower))))
       {:status :failed
        :reason :invalid-upper-flux
        :upper-n1 upper-n1
        :lower-trial lower
        :trials trials}

       :else
       (let [upper (evaluate-trial
                    pressure-derivatives problem upper-n1 ode-options)
             trials (inc trials)]

         (cond
           (not= :success (:status upper))
           {:status :failed
            :reason :integration-failed
            :lower-trial lower
            :trial upper
            :trials trials}

           (not (finite-number? (:residual upper)))
           {:status :failed
            :reason :non-finite-residual
            :trial upper
            :trials trials}

           (>= (:residual upper) 0.0)
           {:status :success
            :bracket [(:n1 lower) (:n1 upper)]
            :lower-trial lower
            :upper-trial upper
            :trials trials}

           :else
           (recur upper
                  (* 2.0 upper-n1)
                  trials)))))))

(def default-solver-options
  {:residual-tol      1.0e-3
   :max-bracket-trials 32
   :max-iterations    64
   :ode-options       {}})

(defn sb-mass-flow
  "m_dot_1 - Antimony mass flow in kg/s.
  Molar flux in mol/(m^2*s), area in m^2,
  Sb4 molar mass in kg/mol."
  [molar-flux area molar-mass]
  (* molar-mass molar-flux area))

(defn solve-with
  "Solve the tube boundary-value problem by shooting with the supplied
  pressure-derivatives function. See integrate-trial for its signature.
  Returns the Sb4 molar flux N_1 in mol/(m^2*s),
  the pressure profile in Pa, and solver diagnostics.
  Residual tolerance in Pa."
  ([pressure-derivatives problem]
   (solve-with pressure-derivatives problem {}))

  ([pressure-derivatives problem options]
   (let [{:keys [residual-tol
                 max-bracket-trials
                 max-iterations
                 ode-options]}
         (merge default-solver-options options)]

     (when-not (and (finite-number? residual-tol)
                    (pos? residual-tol)
                    (integer? max-iterations)
                    (pos? max-iterations))
       (throw
        (ex-info "Invalid shooting solver options."
                 {:options options})))

     (let [{:keys [status
                   bracket
                   lower-trial
                   upper-trial
                   trials]
            :as bracket-result}
           (find-shooting-bracket
            pressure-derivatives problem ode-options max-bracket-trials)]

       (if (not= status :success)

         (assoc bracket-result :stage :bracketing)

         (let [[a b] bracket

               cache (volatile!
                      {(double a) lower-trial
                       (double b) upper-trial})

               residual-fn
               (fn [n1]
                 (let [trial
                       (or (get @cache n1)
                           (let [result
                                 (evaluate-trial
                                  pressure-derivatives problem n1 ode-options)]
                             (vswap! cache assoc n1 result)
                             result))]

                   (if (and (= :success (:status trial))
                            (finite-number? (:residual trial)))
                     (:residual trial)
                     ##NaN)))

               root-result
               (root/bisect
                residual-fn a b
                residual-tol max-iterations)

               trial (get @cache (:x root-result))]

           (if (= :success (:status root-result))

             (assoc trial
                    :mass-flow (sb-mass-flow
                                (:n1 trial)
                                (:area problem)
                                (:sb4-molar-mass problem))
                    :root-result root-result
                    :bracket-trials trials)

             {:status :failed
              :stage :shooting
              :reason (cond
                        (not= :success (:status trial))
                        :integration-failed

                        (not (finite-number? (:residual trial)))
                        :non-finite-residual

                        :else
                        (:reason root-result))
              :trial trial
              :root-result root-result
              :bracket-trials trials})))))))

(defn solve
  "Solve the tube boundary-value problem by shooting.
  Select :cpim (the default) or :dgm via :model in options.
  Return the selected model with the result and diagnostics.
  N_1 in mol/(m^2*s), pressures and residual tolerance in Pa."
  ([problem]
   (solve problem {}))
  ([problem options]
   (let [model (get options :model :cpim)
         [pressure-derivatives problem]
         (case model
           :cpim [cpim/pressure-derivatives problem]
           :dgm [dgm/pressure-derivatives
                 (update problem :coefficients dgm/prepare-coefficients)]
           (throw (ex-info "Unknown tube transport model."
                           {:model model :supported-models [:cpim :dgm]})))]
     (assoc (solve-with pressure-derivatives problem (dissoc options :model))
            :model model))))

(defn distillation-time
  "t - Distillation time in seconds.
  Antimony mass in kg, mass flow in kg/s.
  Positive mass at zero flow requires infinite time."
  [mass mass-flow]
  (when-not (and (valid-si-value? mass true)
                 (valid-si-value? mass-flow true))
    (throw
     (ex-info "Invalid distillation parameters."
              {:mass mass
               :mass-flow mass-flow})))

  (cond
    (zero? mass)      0.0
    (zero? mass-flow) ##Inf
    :else             (/ mass mass-flow)))
