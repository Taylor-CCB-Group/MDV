import { z } from "zod/v4";
import type { ComputedNodeSpec } from "@/computed/computedSpec";
import { columnInput, domainInput, frameInput } from "@/computed/inputs";
import { defineOp } from "@/computed/ops";
import { typedArrayBytes } from "@/computed/resultCache";
import { type CrossPcfResult, runCrossPcf } from "@/spatial_stats/crossPcf";
import type { DomainSource } from "@/spatial_stats/domainSource";
import type { DomainSourceRef } from "@/spatial_stats/domainSourceRef";

export const CrossPcfParamsSchema = z.object({
    /** In the frame's unit. */
    rMax: z.number().positive(),
    nBins: z.number().int().positive(),
    /** Clip each anchor's annulus to the domain: exact near the boundary. */
    edgeCorrected: z.boolean(),
    /** Restrict cells to this region's rows (with a `regionColumn` input). */
    region: z.string().optional(),
});
export type CrossPcfNodeParams = z.infer<typeof CrossPcfParamsSchema>;

/**
 * Cross-PCF matrix of the cells inside a domain: a node with a `value` output.
 *
 * Inputs: `x`, `y` and `type` columns, `domain`, `frame`, and `regionColumn` when cells are
 * restricted to a region. The domain and the cells go through the same frame, and the frame's key
 * is its matrix, so changing where the µm scale comes from invalidates the result.
 */
export const crossPcfOp = defineOp<CrossPcfNodeParams, CrossPcfResult>({
    id: "crossPcf",
    version: 1,
    params: CrossPcfParamsSchema,
    sizeOf: typedArrayBytes,
    run: {
        worker: (ctx, inputs, { region, ...params }) => {
            const regionColumn = inputs.regionColumn ? columnInput(inputs, "regionColumn") : undefined;
            return runCrossPcf(
                {
                    x: columnInput(inputs, "x"),
                    y: columnInput(inputs, "y"),
                    type: columnInput(inputs, "type"),
                    region: regionColumn && region !== undefined ? { column: regionColumn, value: region } : undefined,
                    source: domainInput(inputs, "domain"),
                    frame: frameInput(inputs, "frame"),
                },
                params,
                ctx.signal,
            );
        },
    },
});

export type CrossPcfNodeOptions = {
    id: string;
    datasource: string;
    /** What the window is, and what it resolves to now: the source's columns are the x/y inputs. */
    domain: DomainSourceRef;
    source: DomainSource;
    typeColumn: string;
    /** `regions.region_field`; used when the source is restricted to a region. */
    regionField?: string;
    rMax: number;
    nBins: number;
    edgeCorrected: boolean;
    /** Applied only when the store leaves its unit unstated. */
    micrometresPerUnit?: number;
};

/** The node a cross-PCF chart evaluates. Not stored yet: the chart's config is still the source. */
export function crossPcfNodeSpec(o: CrossPcfNodeOptions): ComputedNodeSpec {
    const ds = o.datasource;
    const [x, y] = o.source.columns;
    const region = o.source.region;
    const regionField = region !== undefined ? o.regionField : undefined;
    return {
        id: o.id,
        op: crossPcfOp.id,
        opVersion: crossPcfOp.version,
        inputs: {
            x: { kind: "column", datasource: ds, field: x },
            y: { kind: "column", datasource: ds, field: y },
            type: { kind: "column", datasource: ds, field: o.typeColumn },
            ...(regionField ? { regionColumn: { kind: "column", datasource: ds, field: regionField } } : {}),
            domain: { kind: "domain", datasource: ds, ref: o.domain },
            frame: {
                kind: "frame",
                datasource: ds,
                region,
                micrometresPerUnit: o.micrometresPerUnit && o.micrometresPerUnit > 0 ? o.micrometresPerUnit : undefined,
            },
        },
        params: {
            rMax: o.rMax,
            nBins: o.nBins,
            edgeCorrected: o.edgeCorrected,
            ...(regionField ? { region } : {}),
        },
        output: { kind: "value", type: "crossPcf" },
    };
}
