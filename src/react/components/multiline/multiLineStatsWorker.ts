import { serveWorkerQueries } from "@/lib/workerPool";
import { computeMultiLineDensities } from "./multiLineStats";

serveWorkerQueries(computeMultiLineDensities);
