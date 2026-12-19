/*
 * Licensed to the Hipparchus project under one or more
 * contributor license agreements.  See the NOTICE file distributed with
 * this work for additional information regarding copyright ownership.
 * The Hipparchus project licenses this file to You under the Apache License, Version 2.0
 * (the "License"); you may not use this file except in compliance with
 * the License.  You may obtain a copy of the License at
 *
 *      https://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */
package org.hipparchus.optim.nonlinear.vector.constrained.sqp.hock_shittkowski;

import org.hipparchus.linear.Array2DRowRealMatrix;
import org.hipparchus.linear.ArrayRealVector;
import org.hipparchus.linear.RealVector;
import org.hipparchus.linear.RealMatrix;
import org.hipparchus.optim.InitialGuess;
import org.hipparchus.optim.SimpleBounds;
import org.hipparchus.optim.nonlinear.scalar.ObjectiveFunction;
import org.hipparchus.optim.nonlinear.vector.constrained.GradientMode;
import org.hipparchus.optim.nonlinear.vector.constrained.EqualityConstraint;
import org.hipparchus.optim.nonlinear.vector.constrained.LinearInequalityConstraint;
import org.hipparchus.optim.nonlinear.vector.constrained.LagrangeSolution;
import org.hipparchus.optim.nonlinear.vector.constrained.SQPOptimizerS2;
import org.hipparchus.optim.nonlinear.vector.constrained.SQPOption;
import org.hipparchus.optim.nonlinear.vector.constrained.TwiceDifferentiableFunction;
import org.hipparchus.util.FastMath;
import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * TP390 from Schittkowski's PROB.FOR: 19 variables, one linear inequality,
 * eleven nonlinear equalities from TP390A, and simple bounds.
 * The objective is scaled by 1e-4 to match the reference value FEX.
 */
public class HS390Test {

    private static final int DIM = 19;
    private static final int NUM_EQ = 11;

    private static class HS390Obj extends TwiceDifferentiableFunction {

        @Override
        public int dim() {
            return DIM;
        }

        @Override
        public double value(RealVector x) {
            final double x1 = x.getEntry(0);
            final double x2 = x.getEntry(1);
            final double x12 = x.getEntry(11);
            final double x13 = x.getEntry(12);
            final double x14 = x.getEntry(13);
            final double x16 = x.getEntry(15);
            final double x17 = x.getEntry(16);
            final double x18 = x.getEntry(17);
            final double x19 = x.getEntry(18);

            final double zi1 = 25.0 * FastMath.pow(2268.0 * x16 * x1, 0.827);
            final double zi2 = 1.75e5 * x17 + 3.65e4 * FastMath.pow(x17, 0.182);
            final double zi3 = 12.6 * x18 + 5.35 * FastMath.pow(10.0, 3.378) / FastMath.pow(x18, 0.126);
            final double termLast = 1.15e3 * (x1 * (x13 - x14) +
                                             x2 * (1.0 + x12) -
                                             3.0 * (1.0 - x19));
            return 1.4 * (zi1 + zi2 + zi3 + 1.095e4 + termLast) / 1.0e4;
        }

        @Override
        public RealVector gradient(RealVector x) {
            final double eps = 1.0e-6;
            final double[] g = new double[DIM];
            for (int j = 0; j < DIM; j++) {
                final double xj = x.getEntry(j);
                final double h = eps * FastMath.max(1.0, FastMath.abs(xj));
                final RealVector xp = x.copy();
                final RealVector xm = x.copy();
                xp.setEntry(j, xj + h);
                xm.setEntry(j, xj - h);
                g[j] = (value(xp) - value(xm)) / (2.0 * h);
            }
            return new ArrayRealVector(g, false);
        }

        @Override
        public RealMatrix hessian(RealVector x) {
            return new Array2DRowRealMatrix(DIM, DIM);
        }
    }

    /** Nonlinear equality constraints PSI(1), ..., PSI(11) from TP390A. */
    private static class HS390Eq extends EqualityConstraint {

        HS390Eq() {
            super(new ArrayRealVector(NUM_EQ));
        }

        @Override
        public int dim() {
            return DIM;
        }

        @Override
        public RealVector value(RealVector x) {
            return new ArrayRealVector(computePsi(x), false);
        }

        @Override
        public RealMatrix jacobian(RealVector x) {
            final RealMatrix J = new Array2DRowRealMatrix(NUM_EQ, DIM);
            final double eps = 1.0e-6;
            for (int j = 0; j < DIM; j++) {
                final double xj = x.getEntry(j);
                final double h = eps * FastMath.max(1.0, FastMath.abs(xj));
                final RealVector xp = x.copy();
                final RealVector xm = x.copy();
                xp.setEntry(j, xj + h);
                xm.setEntry(j, xj - h);
                final RealVector gp = value(xp);
                final RealVector gm = value(xm);
                for (int i = 0; i < NUM_EQ; i++) {
                    J.setEntry(i, j, (gp.getEntry(i) - gm.getEntry(i)) / (2.0 * h));
                }
            }
            return J;
        }

        /** Evaluate the equations of TP390A.
         * @param x current point
         * @return the eleven equality residuals
         */
        private double[] computePsi(RealVector x) {
            final double[] psi = new double[NUM_EQ];
            final double x1 = x.getEntry(0);
            final double x2 = x.getEntry(1);
            final double x3 = x.getEntry(2);
            final double x4 = x.getEntry(3);
            final double x5 = x.getEntry(4);
            final double x6 = x.getEntry(5);
            final double x7 = x.getEntry(6);
            final double x8 = x.getEntry(7);
            final double x9 = x.getEntry(8);
            final double x10 = x.getEntry(9);
            final double x11 = x.getEntry(10);
            final double x12 = x.getEntry(11);
            final double x13 = x.getEntry(12);
            final double x14 = x.getEntry(13);
            final double x15 = x.getEntry(14);
            final double x16 = x.getEntry(15);
            final double x17 = x.getEntry(16);
            final double x18 = x.getEntry(17);
            final double x19 = x.getEntry(18);

            final double AK = 0.0259 * 25.0 / FastMath.pow(20.0, 0.656);
            final double XZ4 = x3 * FastMath.exp(-AK * x16);
            final double ZJ1 = -(x1 * x13 * XZ4 + 300.0 * x19);
            psi[0] = ZJ1 + x1 * x3 - x2 * x5 * x12;

            final double YZ4 = x7 + 0.5 * (x3 - XZ4);
            final double ZJ2 = -x13 * x1 * YZ4;
            psi[1] = ZJ2 + x1 * x7 - x2 * x9 * x12;

            final double ZJ3 = -300.0 * (1.0 - x19) + 3.0 * x6 * (1.0 - x19) - x1 * x14 * XZ4;
            psi[2] = ZJ3 + x2 * (x4 - x6) + x1 * x6 * x14;

            final double ZJ4 = 3.0 * x11 * (1.0 - x19) + x1 * x14 * (x11 - YZ4);
            psi[3] = ZJ4 + x2 * (x8 - x11);

            final double ZJ5 = x17 * (0.48 * x5 * x9 / (100.0 + x5));
            psi[4] = -2.0 * ZJ5 + x2 * (x4 - x5);
            psi[5] = ZJ5 + x2 * (x8 - x9) - 0.048 * x9 * x17;

            final double ZK7 = x1 * (1.0 - x13 - x14);
            final double QZ12 = x1 * (1.0 - x13 - x14) + x2 * (1.0 - x12);
            psi[6] = -ZK7 * XZ4 + x6 * QZ12 - x2 * x5 * (1.0 - x12);

            final double ZJ8 = x10 * QZ12 - ZK7 * YZ4;
            psi[7] = ZJ8 - x2 * x9 * (1.0 - x12);

            psi[8] = 6.0 * (1.0 - x15) * (20.0 - x6)
                   + x11 * (x2 - 3.0 * (1.0 - x15) - x1 * x14)
                   + 3.0 * x19 * x11 - x10 * QZ12;

            final double CK = 7.4 * 2.0 * FastMath.pow(1.2, 4.0) / 2.31e4;
            final double TEST = -CK * x18 / QZ12;
            final double ZJ10 = -2.1 * FastMath.sqrt(FastMath.abs(x10)) *
                                FastMath.exp(FastMath.min(99.0, TEST));
            psi[9] = ZJ10 + 2.0 * (20.0 - x6);
            psi[10] = (1.0 - x13) * x1 - x12 * x2 - 3.0 * x19;
            return psi;
        }
    }

    @Test
    @Disabled("TP390 does not converge to the reference solution; excluded by the original TESTP.FOR driver")
    public void testHS390_optimization() {
        final double[] x0 = {0.02, 4.0, 100.0, 100.0, 15.0, 15.0, 100.0,
                             1000.0, 1000.0, 1000.0, 9000.0, 0.001, 0.001,
                             1.0, 0.001, 0.001, 0.1, 8000.0, 0.001};

        final double[] lower = new double[DIM];
        final double[] upper = new double[DIM];
        for (int i = 0; i < DIM; i++) {
            lower[i] = 1.0e-5;
            upper[i] = 1.0e5;
        }
        upper[0] = 50.0;
        upper[1] = 50.0;
        for (int i = 2; i <= 5; i++) {
            upper[i] = 100.0;
        }
        for (int i = 11; i <= 14; i++) {
            upper[i] = 1.0;
        }
        upper[15] = 50.0;
        upper[16] = 50.0;
        final SimpleBounds bounds = new SimpleBounds(lower, upper);

        // G(1) = 1 - X(13) - X(14) >= 0, expressed as A*x >= b.
        final RealMatrix a = new Array2DRowRealMatrix(1, DIM);
        a.setEntry(0, 12, -1.0);
        a.setEntry(0, 13, -1.0);
        final LinearInequalityConstraint inequality =
                new LinearInequalityConstraint(a, new ArrayRealVector(new double[] {-1.0}));

        final SQPOptimizerS2 opt = HSProblemTestUtils.newOptimizer();
        final SQPOption option = new SQPOption();
        option.setGradientMode(GradientMode.CENTRAL);
        final LagrangeSolution sol = opt.optimize(
                option, new InitialGuess(x0), new ObjectiveFunction(new HS390Obj()),
                new HS390Eq(), inequality, bounds);

        final double f = sol.getValue();
        final double fExpected = 0.244724654e2;
        final double tolF = 1.0e-2 * (FastMath.abs(fExpected) + 1.0);
        assertTrue(f < fExpected + tolF,
                   "HS390: expected F approximately " + fExpected + " but got F = " + f);
    }
}
