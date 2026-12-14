import type { OpDescriptor } from "intraspatial/graph/descriptor";
import type { z } from "zod";
import { type ComputedOp, defineOp, type HostRuntime, type PortKind } from "@/computed/ops";

/**
 * An op for a test: its descriptor needs only a name, version and params (label, ports, category
 * and help are optional), with its runtime in the same object.
 */
export function testOp<P extends z.ZodObject, R>(
    o: { name: string; version: number; params: P } & Partial<
        Omit<OpDescriptor<P, PortKind>, "name" | "version" | "params">
    > &
        HostRuntime<z.output<P>, R>,
): ComputedOp<P, R> {
    const { run, perSample, sizeOf, cacheEntries, ...descriptor } = o;
    return defineOp(
        { label: o.name, inputs: [], outputs: [], ...descriptor },
        {
            run,
            perSample,
            sizeOf,
            cacheEntries,
        },
    );
}
