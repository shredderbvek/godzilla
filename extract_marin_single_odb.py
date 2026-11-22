#!/usr/bin/env python
"""Extract Marin single-crystal results from an Abaqus ODB to CSV.

Usage:
  abaqus python extract_marin_single_odb.py JOB.odb [results.csv]
"""

from __future__ import print_function

import math
import sys

from odbAccess import openOdb


GSS_SDVS = list(range(11, 23))
SLIP_RATE_SDVS = list(range(59, 71))


def value_key(value):
    instance = getattr(value, "instance", None)
    instance_name = instance.name if instance is not None else ""
    return (
        instance_name,
        getattr(value, "elementLabel", 0),
        getattr(value, "integrationPoint", 0),
    )


def scalar(data):
    if isinstance(data, (tuple, list)):
        return float(data[0])
    return float(data)


def volume_weights(frame):
    if "IVOL" not in frame.fieldOutputs.keys():
        return {}
    return dict(
        (value_key(value), scalar(value.data))
        for value in frame.fieldOutputs["IVOL"].values
    )


def weighted_component(field, component, weights):
    labels = list(field.componentLabels)
    component_index = labels.index(component)
    numerator = 0.0
    denominator = 0.0
    for value in field.values:
        weight = weights.get(value_key(value), 1.0)
        numerator += float(value.data[component_index]) * weight
        denominator += weight
    if denominator == 0.0:
        raise RuntimeError("Zero integration-point volume while averaging " + component)
    return numerator / denominator


def weighted_scalar(frame, field_name, weights, default=None):
    if field_name not in frame.fieldOutputs.keys():
        if default is not None:
            return default
        raise RuntimeError("Missing field output " + field_name)
    numerator = 0.0
    denominator = 0.0
    for value in frame.fieldOutputs[field_name].values:
        weight = weights.get(value_key(value), 1.0)
        numerator += scalar(value.data) * weight
        denominator += weight
    if denominator == 0.0:
        raise RuntimeError("Zero integration-point volume while averaging " + field_name)
    return numerator / denominator


def find_named_node_set(assembly, set_name):
    target = set_name.upper()
    for name in assembly.nodeSets.keys():
        if name.upper() == target:
            return assembly.nodeSets[name], "assembly node set " + name

    for instance_name in assembly.instances.keys():
        instance = assembly.instances[instance_name]
        for name in instance.nodeSets.keys():
            if name.upper() == target:
                return instance.nodeSets[name], (
                    "instance node set %s.%s" % (instance_name, name)
                )
    return None, None


def find_top_nodes_by_coordinate(assembly):
    nodes = []
    for instance_name in assembly.instances.keys():
        instance = assembly.instances[instance_name]
        for node in instance.nodes:
            nodes.append((instance_name, node.label, float(node.coordinates[2])))

    if not nodes:
        raise RuntimeError("ODB assembly contains no nodes")

    z_min = min(node[2] for node in nodes)
    z_max = max(node[2] for node in nodes)
    tolerance = max(
        1.0e-10,
        1.0e-8 * max(1.0, abs(z_min), abs(z_max), z_max - z_min),
    )
    keys = set(
        (name, label)
        for name, label, z_coordinate in nodes
        if abs(z_coordinate - z_max) <= tolerance
    )
    if not keys:
        raise RuntimeError("Could not identify nodes on the maximum-z face")
    return keys, z_min, z_max


def nodal_value_key(value):
    instance = getattr(value, "instance", None)
    instance_name = instance.name if instance is not None else ""
    return instance_name, getattr(value, "nodeLabel", 0)


def average_top_u3(frame, top_set, top_node_keys):
    displacement = frame.fieldOutputs["U"]
    if top_set is not None:
        values = displacement.getSubset(region=top_set).values
    else:
        values = [
            value
            for value in displacement.values
            if nodal_value_key(value) in top_node_keys
        ]
    if not values:
        raise RuntimeError("No U values found for the identified top-face nodes")
    return sum(float(value.data[2]) for value in values) / float(len(values))


def write_csv(path, columns, rows):
    stream = open(path, "w")
    try:
        stream.write(",".join(columns) + "\n")
        for row in rows:
            stream.write(",".join("%.15g" % row[column] for column in columns) + "\n")
    finally:
        stream.close()


def main():
    if len(sys.argv) not in (2, 3):
        print("Usage: abaqus python extract_marin_single_odb.py JOB.odb [results.csv]")
        return 2

    odb_path = sys.argv[1]
    output_path = sys.argv[2] if len(sys.argv) == 3 else "abaqus_results.csv"
    odb = openOdb(path=odb_path, readOnly=True)
    try:
        if "COMPRESSION" not in odb.steps.keys():
            raise RuntimeError("ODB does not contain the COMPRESSION step")

        assembly = odb.rootAssembly
        top_node_keys, z_min, z_max = find_top_nodes_by_coordinate(assembly)
        initial_height = z_max - z_min
        if initial_height <= 0.0:
            raise RuntimeError("Initial specimen height must be positive")

        print(
            "ODB geometry: %d top nodes, z_min=%g, z_max=%g, L0=%g"
            % (len(top_node_keys), z_min, z_max, initial_height)
        )

        top_set, top_description = find_named_node_set(assembly, "TOP")
        if top_set is None:
            print("TOP node set was not found; using the initial maximum-z face")
        else:
            print("Using " + top_description)

        rows = []
        for frame in odb.steps["COMPRESSION"].frames:
            weights = volume_weights(frame)
            top_u3 = average_top_u3(frame, top_set, top_node_keys)
            initial_frame = abs(float(frame.frameValue)) < 1.0e-14
            stretch = 1.0 + top_u3 / initial_height
            if stretch <= 0.0:
                raise RuntimeError("Invalid top displacement U3=%g" % top_u3)

            row = {
                "true_compressive_strain": -math.log(stretch),
                "time": float(frame.frameValue),
            }

            if "S" in frame.fieldOutputs.keys():
                stress = frame.fieldOutputs["S"]
                for label, column in (
                    ("S11", "stress_xx"),
                    ("S22", "stress_yy"),
                    ("S33", "stress_zz"),
                    ("S12", "stress_xy"),
                    ("S13", "stress_xz"),
                    ("S23", "stress_yz"),
                ):
                    row[column] = weighted_component(stress, label, weights)
            elif initial_frame:
                for column in (
                    "stress_xx",
                    "stress_yy",
                    "stress_zz",
                    "stress_xy",
                    "stress_xz",
                    "stress_yz",
                ):
                    row[column] = 0.0
            else:
                raise RuntimeError("Missing S field output after the initial frame")

            row["true_compressive_stress"] = -row["stress_zz"]

            for index, sdv in enumerate(GSS_SDVS):
                row["gss_%d" % index] = weighted_scalar(
                    frame,
                    "SDV%d" % sdv,
                    weights,
                    default=3.7 if initial_frame else None,
                )
            for index, sdv in enumerate(SLIP_RATE_SDVS):
                row["slip_rate_%d" % index] = weighted_scalar(
                    frame,
                    "SDV%d" % sdv,
                    weights,
                    default=0.0 if initial_frame else None,
                )
            rows.append(row)

        columns = [
            "true_compressive_strain",
            "time",
            "true_compressive_stress",
            "stress_xx",
            "stress_yy",
            "stress_zz",
            "stress_xy",
            "stress_xz",
            "stress_yz",
        ]
        columns.extend("gss_%d" % index for index in range(12))
        columns.extend("slip_rate_%d" % index for index in range(12))
        write_csv(output_path, columns, rows)

        print("Wrote %d frames to %s" % (len(rows), output_path))
        print("Final true strain: %.12g" % rows[-1]["true_compressive_strain"])
        print("Final true stress: %.12g MPa" % rows[-1]["true_compressive_stress"])
    finally:
        odb.close()

    return 0


if __name__ == "__main__":
    sys.exit(main())
