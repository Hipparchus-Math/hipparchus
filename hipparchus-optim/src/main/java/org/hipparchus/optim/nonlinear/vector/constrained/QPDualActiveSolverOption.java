/*
 * Licensed to the Hipparchus project under one or more
 * contributor license agreements.  See the NOTICE file distributed with
 * this work for additional information regarding copyright ownership.
 * The Hipparchus project licenses this file to You under the Apache License, Version 2.0
 * (the "License"); you may not use this file except in compliance with
 * the License.  You may obtain a copy of the License at
 *
 * https://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */
package org.hipparchus.optim.nonlinear.vector.constrained;

import org.hipparchus.optim.OptimizationData;
import org.hipparchus.util.Precision;

/** Options for dual active-set method.
 */
public class QPDualActiveSolverOption implements OptimizationData  {

    /** Default tolerance for constraint satisfaction */
    public static final double DEFAULT_EPSILON = Precision.EPSILON;//>0

     /** Default Matrix Mode */
    public static final QPMatrixMode DEFAULT_MATRIX_MODE = QPMatrixMode.FULL;

    /** Default value of the legacy relaxed feasibility tolerance.
     * @deprecated since 5.1, relaxed feasibility is no longer used by the solver.
     */
    @Deprecated(since = "5.1")
    public static final double DEFAULT_EPSILON_RELAXATION = 1.0e-12;

    /** Tolerance for constraint satisfaction */
    private double eps;

    /** Legacy tolerance retained only for source and binary compatibility. */
    private double epsRelaxation;

    /** Matrix Mode */
    private QPMatrixMode matrixMode;


    public QPDualActiveSolverOption()
    {
        this.eps=DEFAULT_EPSILON;
        this.epsRelaxation=DEFAULT_EPSILON_RELAXATION;
        this.matrixMode=DEFAULT_MATRIX_MODE;
    }

    /** Set tolerance for convergence
     *  typical 1.0e-16 to 1.0e-9
     * @param eps tolerance for convergence
     */
    public void setEps(final double eps) {
        this.eps = eps;
    }

    /** get tolerance for convergence and active constraint evaluation.
     * @return tolerance for convergence and active constraint evaluation
     */
    public double getEps() {
        return eps;
    }

    /** Set the legacy relaxed feasibility tolerance.
     * <p>The value is retained for compatibility but is no longer used by the solver.</p>
     * @param epsRelaxation legacy relaxed feasibility tolerance
     * @deprecated since 5.1, use {@link #setEps(double)} to set the convergence tolerance.
     */
    @Deprecated(since = "5.1")
    public void setEpsRelaxation(final double epsRelaxation) {
        this.epsRelaxation = epsRelaxation;
    }

    /** Get the legacy relaxed feasibility tolerance.
     * @return the retained legacy value, which is not used by the solver
     * @deprecated since 5.1, use {@link #getEps()} for the convergence tolerance.
     */
    @Deprecated(since = "5.1")
    public double getEpsRelaxation() {
        return epsRelaxation;
    }

     /** Set MatrixMode.
      *
      * @param matrixMode  matrix mode
      */
    public void setMatrixMode(final QPMatrixMode matrixMode)
    {
        this.matrixMode=matrixMode;
    }

    /** Get MatrixMode
     * @return matric mode
     */
     public QPMatrixMode getMatrixMode()
    {
      return  this.matrixMode;
    }
}
