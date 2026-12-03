"""Recovery optimization using Fixstars Amplify Annealing Engine.

SETUP:
    python3 -m pip install "amplify>=1.7,<2"
    export AMPLIFY_TOKEN="your_api_token"

RUN:
    python3 recovery_edge_encoding_amplify_api.py input_file -t 30

Add --dry-run to check the model conversion locally without an API token.
The input format, output edges and conservation nodes match the source script.
Resilience loss is measured AFTER each repair action.
"""

import ast
import math
import os
import sys
from datetime import timedelta
from amplify import (
    AmplifyAEClient, ConstraintList, Model, Poly,
    VariableGenerator, equal_to, less_equal, solve,
)

MAX_CAPACITY = 60  # Fully recovered system flow (per recovery step)

# some infos are hard-coded for the given example
output_edges = [(19,25),(20,26),(21,27),(22,28),(23,29),(24,30)]
edge_to_equipment = {
    (1, 4): 1,
    (2, 5): 2,
    (3, 6): 3,
    (4, 7): 4,
    (4, 8): 5,
    (5, 7): 6,
    (5, 8): 7,
    (6, 7): 8,
    (6, 8): 9,
    (7, 8): 10,
    (8, 7): 10,
    (7, 9): 11,
    (8, 10): 12,
    (9, 11): 13,
    (9, 12): 14,
    (10, 11): 15,
    (10, 12): 16,
    (11, 13): 17,
    (12, 14): 18,
    (13, 15): 19,
    (13, 16): 20,
    (14, 15): 21,
    (14, 16): 22,
    (15, 16): 23,
    (16, 15): 23,
    (15, 17): 24,
    (16, 18): 25,
    (17, 19): 26,
    (17, 20): 27,
    (17, 21): 28,
    (17, 22): 29,
    (17, 23): 30,
    (17, 24): 31,
    (18, 19): 32,
    (18, 20): 33,
    (18, 21): 34,
    (18, 22): 35,
    (18, 23): 36,
    (18, 24): 37,
    (19, 25): 38,
    (20, 26): 39,
    (21, 27): 40,
    (22, 28): 41,
    (23, 29): 42,
    (24, 30): 43
}


def read_input():
    with open(sys.argv[1], 'r') as input_file:
        n = int(input_file.readline().strip())
        if n < 31:
            raise ValueError('The hard-coded output edges require at least 31 nodes.')

        edge_list = []
        edge_weights = {}
        source = 0
        sink = n - 1

        for u in range(n):
            line = input_file.readline().split()
            if len(line) != n:
                raise ValueError(f'Expected {n} capacities in row {u}.')
            for v in range(n):
                weight = int(line[v])
                if weight < 0:
                    raise ValueError('Edge capacities must be nonnegative integers.')
                if weight != 0:
                    edge_list.append((u, v))
                    edge_weights[u, v] = weight

        damaged = ast.literal_eval(input_file.readline().strip())

    if not isinstance(damaged, (list, tuple, set)):
        raise ValueError('Expected a collection of broken edges.')

    broken_edges = []
    for edge in damaged:
        if (not isinstance(edge, (list, tuple)) or len(edge) != 2
                or any(type(v) is not int for v in edge)):
            raise ValueError(f'Invalid broken edge: {edge!r}')
        edge = tuple(edge)
        if edge not in edge_weights or edge not in edge_to_equipment:
            raise ValueError(f'Unknown or absent equipment edge: {edge}')
        if edge not in broken_edges:
            broken_edges.append(edge)

    for edge in output_edges:
        if edge not in edge_weights:
            raise ValueError(f'Missing output edge: {edge}')

    return n, source, sink, edge_list, edge_weights, broken_edges


def build_model(n, source, sink, edge_list, edge_weights, broken_edges):
    gen = VariableGenerator()

    # E10 and E23 share one repair action across both directed edges.
    for forward, reverse in [((7,8), (8,7)), ((15,16), (16,15))]:
        if forward in broken_edges or reverse in broken_edges:
            if forward not in edge_weights or reverse not in edge_weights:
                raise ValueError(f'Shared equipment requires both {forward} and {reverse}.')
            broken_edges[:] = list(dict.fromkeys(
                forward if edge == reverse else edge for edge in broken_edges
            ))

    k = len(broken_edges)

    # Define recovery variables.
    recovery_vars = {
        (u,v,t): gen.scalar('Binary', name=f'x_{u}_{v}_{t}')
        for u,v in broken_edges for t in range(1,k+1)
    }

    # Define bounded integer flow variables. Amplify encodes them for AE.
    y_vars = {
        (u,v,t): gen.scalar(
            'Integer', bounds=(0, edge_weights[u,v]), name=f'y_{u}_{v}_{t}'
        )
        for u,v in edge_list for t in range(1,k+1)
    }

    constraints = ConstraintList()

    # Exactly t pieces of equipment have been recovered at step t.
    for t in range(1,k+1):
        constraints += equal_to(
            sum((recovery_vars[u,v,t] for u,v in broken_edges), Poly()),
            t, label=f'number_recovered_{t}',
        )

    # Recovered equipment remains functional.
    for t in range(1,k):
        for u,v in broken_edges:
            constraints += less_equal(
                recovery_vars[u,v,t] - recovery_vars[u,v,t+1],
                0, label=f'remains_functional_{u}_{v}_{t}',
            )

    # Flow can pass through damaged equipment only after repair.
    repair_state = {edge: edge for edge in broken_edges}
    if (7,8) in repair_state:
        repair_state[8,7] = (7,8)
    if (15,16) in repair_state:
        repair_state[16,15] = (15,16)

    for (u,v), (repair_u,repair_v) in repair_state.items():
        for t in range(1,k+1):
            constraints += less_equal(
                y_vars[u,v,t]
                - edge_weights[u,v] * recovery_vars[repair_u,repair_v,t],
                0, label=f'flow_value_bound_{u}_{v}_{t}',
            )

    # Flow conservation, matching range(4,25) in the attached script.
    for v in range(4,25):
        for t in range(1,k+1):
            LHS = sum(
                (y_vars[u,v,t] for u in range(n) if (u,v) in edge_weights),
                Poly(),
            )
            RHS = sum(
                (y_vars[v,w,t] for w in range(n) if (v,w) in edge_weights),
                Poly(),
            )
            constraints += equal_to(
                LHS - RHS, 0, label=f'flow_conserv_{v}_{t}'
            )

    # Sum throughput directly over the last layer of output edges.
    objective = Poly()
    for t in range(1,k+1):
        objective += MAX_CAPACITY - sum(
            (y_vars[u,v,t] for u,v in output_edges), Poly()
        )

    model = Model(objective, constraints)
    return model, recovery_vars, y_vars


def process_solution(result, n, broken_edges, recovery_vars, y_vars, model):
    if len(result) == 0:
        print('No feasible solution returned within the time limit.')
        return False

    # Annealing returns a best-found solution without an optimality proof.
    values = result.best.values

    violated = [
        constraint.label for constraint in model.constraints
        if not constraint.is_satisfied(values)
    ]
    if violated:
        print('Solution violates constraints:', ', '.join(violated))
        return False

    # Verify recovery and flow variable domains as well as model constraints.
    for key, variable in recovery_vars.items():
        value = variable.evaluate(values)
        if not math.isfinite(value) or min(abs(value), abs(value - 1)) > 1e-6:
            print('Invalid recovery value:', key, value)
            return False

    for key, variable in y_vars.items():
        value = variable.evaluate(values)
        domain = variable.as_variable()
        if (not math.isfinite(value) or abs(value - round(value)) > 1e-6
                or value < domain.lower_bound - 1e-6
                or value > domain.upper_bound + 1e-6):
            print('Invalid flow value:', key, value)
            return False

    k = len(broken_edges)
    recovery_seq = []
    for t in range(1,k+1):
        recovered = [
            (u,v) for u,v in broken_edges
            if recovery_vars[u,v,t].evaluate(values) > 0.5
            and (
                t == 1 or recovery_vars[u,v,t-1].evaluate(values) < 0.5
            )
        ]
        if len(recovered) != 1:
            raise ValueError(f'Expected one recovered edge at step {t}; found {recovered}')
        recovery_seq.append(edge_to_equipment[recovered[0]])

    print('Best feasible solution found')
    for t in range(1,k+1):
        flow = sum(y_vars[u,v,t].evaluate(values) for u,v in output_edges)
        print(f'flow at iteration {t} = ', flow)

    print('objective = ', model.objective.evaluate(values))
    print('recovery_seq = ', recovery_seq)
    return True


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(
            'Usage: python3 recovery_edge_encoding_amplify_api.py '
            'input_file [-t seconds] [--dry-run]'
        )

    try:
        time_limit_s = 10
        if '-t' in sys.argv:
            time_limit_s = int(sys.argv[sys.argv.index('-t')+1].strip())
        if time_limit_s <= 0:
            raise ValueError('Time limit must be positive.')

        n, source, sink, edge_list, edge_weights, broken_edges = read_input()
        model, recovery_vars, y_vars = build_model(
            n, source, sink, edge_list, edge_weights, broken_edges
        )

        client = AmplifyAEClient()
        client.parameters.time_limit_ms = timedelta(seconds=time_limit_s)
        dry_run = '--dry-run' in sys.argv

        # A fully repaired input has zero recovery steps and zero loss.
        if not broken_edges:
            print('objective = ', 0)
            print('recovery_seq = ', [])
            sys.exit(0)

        if not dry_run:
            token = open('/home/richard/Desktop/data/fs_ae_token', 'r').readline().strip()
            if not token:
                sys.exit('Set AMPLIFY_TOKEN to your Fixstars Amplify API token.')
            client.token = token

        result = solve(
            model, client,
            integer_encoding_method='Binary',
            filter_solution=True,
            dry_run=dry_run,
        )

        if dry_run:
            print('Amplify model conversion succeeded.')
            print('Number of constraints =', len(model.constraints))
            print('Number of encoded variables =', result.intermediate.num_variables)
        elif not process_solution(
            result, n, broken_edges, recovery_vars, y_vars, model
        ):
            sys.exit(1)
    except (OSError, ValueError, SyntaxError, IndexError, RuntimeError) as error:
        sys.exit(str(error))
