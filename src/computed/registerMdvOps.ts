import { MDV_OPS } from "./mdvOps";
import { registerOps } from "./opRegistry";

/** Registers MDV's ops: imported by the app's computed graph, and awaited before analyses are checked. */
registerOps(...MDV_OPS);
