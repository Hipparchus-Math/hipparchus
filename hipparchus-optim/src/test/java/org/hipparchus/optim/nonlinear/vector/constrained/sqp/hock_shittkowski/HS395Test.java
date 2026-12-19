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

import java.util.Arrays;

import org.hipparchus.linear.ArrayRealVector;
import org.hipparchus.linear.MatrixUtils;
import org.hipparchus.linear.RealMatrix;
import org.hipparchus.linear.RealVector;
import org.hipparchus.optim.InitialGuess;
import org.hipparchus.optim.nonlinear.scalar.ObjectiveFunction;
import org.hipparchus.optim.nonlinear.vector.constrained.EqualityConstraint;
import org.hipparchus.optim.nonlinear.vector.constrained.GradientMode;
import org.hipparchus.optim.nonlinear.vector.constrained.LagrangeSolution;
import org.hipparchus.optim.nonlinear.vector.constrained.SQPOptimizerS2;
import org.hipparchus.optim.nonlinear.vector.constrained.SQPOption;
import org.hipparchus.optim.nonlinear.vector.constrained.TwiceDifferentiableFunction;
import org.hipparchus.util.FastMath;
import org.junit.jupiter.api.Test;

/** Test problem TP395 from the Schittkowski collection. */
public class HS395Test {

    /** Number of variables. */
    private static final int N = 50;

    /** Reference objective value. */
    private static final double F_EXPECTED = 1.9166668;

    @Test
    public void testHS395() {
        final double[] start = new double[N];
        Arrays.fill(start, 2.0);

        final SQPOptimizerS2 optimizer = HSProblemTestUtils.newOptimizer();
        final SQPOption option = new SQPOption();
        option.setGradientMode(GradientMode.CENTRAL);
        final HS395Eq constraint = new HS395Eq();

        final LagrangeSolution sol = optimizer.optimize(option,
                                                        new InitialGuess(start),
                                                        new ObjectiveFunction(new HS395Obj()),
                                                        constraint);

        HSProblemTestUtils.assertExpectedObjective(F_EXPECTED, sol);
    }

    /** Objective function. */
    private static class HS395Obj extends TwiceDifferentiableFunction {

        /** {@inheritDoc} */
        @Override
        public int dim() {
            return N;
        }

        /** {@inheritDoc} */
        @Override
        public double value(final RealVector x) {
            double sum = 0.0;
            for (int i = 0; i < N; ++i) {
                final double xi = x.getEntry(i);
                sum += (i + 1.0) * (xi * xi + FastMath.pow(xi, 4));
            }
            return sum;
        }

        /** {@inheritDoc} */
        @Override
        public RealVector gradient(final RealVector x) {
            final double[] g = new double[N];
            for (int i = 0; i < N; ++i) {
                final double xi = x.getEntry(i);
                g[i] = (i + 1.0) * (2.0 * xi + 4.0 * xi * xi * xi);
            }
            return new ArrayRealVector(g, false);
        }

        /** {@inheritDoc} */
        @Override
        public RealMatrix hessian(final RealVector x) {
            throw new UnsupportedOperationException();
        }

    }

    /** Unit-sphere equality constraint. */
    private static class HS395Eq extends EqualityConstraint {

        /** Simple constructor. */
        HS395Eq() {
            super(new ArrayRealVector(1));
        }

        /** {@inheritDoc} */
        @Override
        public int dim() {
            return N;
        }

        /** {@inheritDoc} */
        @Override
        public RealVector value(final RealVector x) {
            double sum = 0.0;
            for (int i = 0; i < N; ++i) {
                final double xi = x.getEntry(i);
                sum += FastMath.pow(xi, 2);
            }
            return new ArrayRealVector(new double[] { sum - 1.0 }, false);
        }

        /** {@inheritDoc} */
        @Override
        public RealMatrix jacobian(final RealVector x) {
            final RealMatrix jacobian = MatrixUtils.createRealMatrix(1, N);
            for (int i = 0; i < N; ++i) {
                jacobian.setEntry(0, i, 2.0 * x.getEntry(i));
            }
            return jacobian;
        }

    }

}
