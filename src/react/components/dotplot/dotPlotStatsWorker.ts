import { serveWorkerQueries } from "@/lib/workerPool";
import { computeDotPlotStats } from "./dotPlotStats";

serveWorkerQueries(computeDotPlotStats);
