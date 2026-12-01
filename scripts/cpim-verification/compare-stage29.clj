(require '[sb-distillation.experiments.time-grid :as grid]
         '[sb-distillation.physics.thermodynamics :as thermo]
         '[sb-distillation.solver :as solver])

(def c grid/default-study)
(def b (assoc c :receiver-temp nil))
(def a (update b :regulator assoc :max-n2-l-h 1.0 :h2-correction 1.0))
(def scenarios {"A" a "B" b "C" c})

(defn scenario-grid [scenario]
  (grid/cached-grid (scenarios scenario)
                    (if (= scenario "C") "target/distillation-maps" "target/stage29/scenarios")))

(defn control-point [study model setting]
  (let [point (grid/calculate-point study model setting 700 10.0)
        p1-in (thermo/sb-liquid-vapor-pressure 973.15)
        p1-out (grid/receiver-pressure study)
        details (if (zero? setting)
                  {:hydrogen-molar-flow 0.0 :inlet [p1-in 0.0] :outlet [p1-out 0.0]}
                  (let [problem (grid/binary-problem study setting 700 10.0)
                        result (solver/solve problem (assoc (:solver-options study) :model model))]
                    {:hydrogen-molar-flow (:hydrogen-molar-flow problem)
                     :inlet (:state result) :outlet (:outlet-state problem)}))]
    (merge (select-keys point [:mass-flow :days :outlet-pressure :h2-flow]) details)))

(defn change-percent [quantity earlier later]
  (* 100.0 (- (/ (quantity later) (quantity earlier)) 1.0)))

(def point-key (juxt :setting-percent :model :temp-c :diameter-mm))

(defn summarize [values]
  {:min (apply min values) :max (apply max values)
   :mean (/ (reduce + values) (count values))})

(if-let [[scenario] (seq *command-line-args*)]
  (prn {:scenario scenario :calculation-seconds (:calculation-seconds (scenario-grid scenario))})
  (let [grids (into {}
                    (for [scenario ["A" "B" "C"]]
                      [scenario (into {} (map (juxt point-key identity)
                                              (:rows (scenario-grid scenario))))]))]
    (doseq [[setting model] [[0 :cpim] [20 :cpim] [20 :dgm]]]
      (let [control (update-vals scenarios #(control-point % model setting))]
        (prn {:setting setting :model model :control control})
        (doseq [[from to] [["A" "B"] ["B" "C"] ["A" "C"]]]
          (prn {:setting setting :model model :from from :to to
                :control-flow-percent (change-percent :mass-flow (control from) (control to))
                :control-time-percent (change-percent :days (control from) (control to))}))))
    (doseq [[from to] [["A" "B"] ["B" "C"] ["A" "C"]]
            [kind model] [[:pure :cpim] [:binary :cpim] [:binary :dgm]]
            :let [earlier (grids from) later (grids to)
                  keys (sort (filter (fn [[setting model-id]]
                                       (and (= model-id model) (= (= kind :pure) (zero? setting))))
                                     (keys earlier)))]]
      (prn {:kind kind :model model :from from :to to :points (count keys)
            :relative-mass-flow-percent
            (summarize (map #(change-percent :mass-flow (earlier %) (later %)) keys))}))))
