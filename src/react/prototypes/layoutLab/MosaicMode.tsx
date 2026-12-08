/**
 * PROTOTYPE (layout lab) — throwaway. A tiling layout (react-mosaic) hosting the same real charts as
 * dockview does, from the same first tiling. Drag a chart's header onto an edge of another chart to
 * split it, or onto its middle to swap the two; drag a divider to resize both neighbours together.
 * We hold its tree, which is plain data; kept per view in this browser only (`window.__labMosaic`).
 */
import { useRef, useState } from "react";
import { Mosaic, type MosaicChangeMeta, type MosaicNode, MosaicWindow } from "react-mosaic-component";
import "react-mosaic-component/react-mosaic-component.css";
import type { Measurement } from "@/react/layout/gestures";
import { isTileSplit, MIN_TILE, type Tile, type Tiling, tileIds } from "@/react/layout/tiling";
import ChartHost from "./ChartHost";
import type { LabChart } from "./labShared";
import TilingFrame, { loadTiling, saveTiling, startGesture } from "./TilingFrame";
import type { TilingProps } from "./TilingMode";

type Tree = MosaicNode<string> | null;

// the lab's first tilings have no tabs
const toMosaic = (tile: Tile): MosaicNode<string> =>
    !isTileSplit(tile)
        ? tileIds(tile)[0]
        : {
              type: "split",
              direction: tile.split,
              splitPercentages: tile.sizes,
              children: tile.children.map(toMosaic),
          };

type CanvasProps = {
    charts: LabChart[];
    tiling: Tiling;
    saved: { height: number; state: Tree } | null;
    storageKey: string;
    onMeasured: (m: Measurement) => void;
};

function MosaicCanvas({ charts, tiling, saved, storageKey, onMeasured }: CanvasProps) {
    const [tree, setTree] = useState<Tree>(() => saved?.state ?? toMosaic(tiling.root));
    Object.assign(window, { __labMosaic: tree });
    const stopGesture = useRef<() => void>(undefined);
    const begin = (label: string) => {
        stopGesture.current ??= startGesture(label, onMeasured);
    };
    const end = () => {
        stopGesture.current?.();
        stopGesture.current = undefined;
    };
    const onChange = (next: Tree, meta?: MosaicChangeMeta<string>) => {
        if (meta?.type === "resize") begin("mosaic resize");
        setTree(next);
    };
    const onRelease = (next: Tree) => {
        end();
        const ids = charts.map(({ id }) => id);
        saveTiling("mosaic", storageKey, { ids, height: saved?.height ?? tiling.height, state: next });
    };
    return (
        <Mosaic<string>
            className="lab-mosaic"
            value={tree}
            onChange={onChange}
            onRelease={onRelease}
            dropBehavior="split-and-swap"
            resize={{
                minimumPaneSizePercentage: 1,
                minimumPaneSizePx: { row: MIN_TILE.width / 2, column: MIN_TILE.height / 2 },
            }}
            renderTile={(id, path) => {
                const chart = charts.find((c) => c.id === id);
                const title = chart?.title || id;
                return (
                    <MosaicWindow<string>
                        path={path}
                        title={title}
                        onDragStart={() => begin("mosaic move")}
                        onDragEnd={end}
                        renderToolbar={() => (
                            <div className="lab-mosaic-head" title={title}>
                                {title}
                            </div>
                        )}
                    >
                        <div className="lab-tile">{chart && <ChartHost chart={chart.chart} />}</div>
                    </MosaicWindow>
                );
            }}
        />
    );
}

export default function MosaicMode({ charts, panes, onMeasured, storageKey }: TilingProps) {
    const [saved] = useState(() =>
        loadTiling<Tree>(
            "mosaic",
            storageKey,
            charts.map(({ id }) => id),
        ),
    );
    return (
        <TilingFrame panes={panes} savedHeight={saved?.height}>
            {(tiling) => (
                <MosaicCanvas
                    charts={charts}
                    tiling={tiling}
                    saved={saved}
                    storageKey={storageKey}
                    onMeasured={onMeasured}
                />
            )}
        </TilingFrame>
    );
}
