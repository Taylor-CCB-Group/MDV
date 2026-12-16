import type { AnyComputedOp } from "./ops";
import { anchorScreenOp } from "./ops/anchorScreen";
import { crossPcfOp } from "./ops/crossPcf";
import { patchGridOp } from "./ops/patchGrid";
import { zonalStatsOp } from "./ops/zonalStats";

/** The ops MDV's project-level nodes can run. */
export const MDV_OPS: readonly AnyComputedOp[] = [crossPcfOp, patchGridOp, zonalStatsOp, anchorScreenOp];
