import { toPng } from "html-to-image";

const CAPTURE_EXCLUDED_CLASSES = [
    "ciview-ctm-main",
    "ciview-tooltip",
    "tippy-box",
    "tippy-arrow",
    "tippy-backdrop",
    "tippy-content",
];

const rectsIntersect = (a: DOMRect, b: DOMRect) =>
    a.left < b.right && a.right > b.left && a.top < b.bottom && a.bottom > b.top;

/**
 * How far `node` is scrolled within `root`: the scroll offsets of the elements between them. The
 * image is drawn from a copy of the page in which nothing is scrolled, so a node's place in it is
 * where it is on the page plus these.
 */
const scrolledBy = (node: Element, root: HTMLElement) => {
    let left = 0;
    let top = 0;
    for (let el = node.parentElement; el && el !== root; el = el.parentElement) {
        left += el.scrollLeft;
        top += el.scrollTop;
    }
    return { left, top };
};

const shouldIncludeCaptureNode = (
    node: HTMLElement | SVGElement,
    root: HTMLElement,
    rootRect: DOMRect,
    fromTop = false,
) => {
    if (node === root) return true;

    if (node instanceof HTMLElement) {
        if (node.hidden) return false;
        if (node.getAttribute("aria-hidden") === "true") return false;
        if (CAPTURE_EXCLUDED_CLASSES.some((cls) => node.classList.contains(cls))) {
            return false;
        }
    }

    const computedStyle = window.getComputedStyle(node);
    if (computedStyle.display === "none" || computedStyle.visibility === "hidden" || computedStyle.opacity === "0") {
        return false;
    }

    // Only do geometry checks for subtree roots so we prune expensive branches early
    // without paying getBoundingClientRect() on every individual SVG shape.
    const shouldCheckBounds =
        node instanceof HTMLElement || (node instanceof SVGSVGElement && node.ownerSVGElement === null);
    if (!shouldCheckBounds) {
        return true;
    }

    const onPage = node.getBoundingClientRect();
    const by = fromTop ? scrolledBy(node, root) : { left: 0, top: 0 };
    const rect = new DOMRect(onPage.x + by.left, onPage.y + by.top, onPage.width, onPage.height);
    const hasNoBox =
        rect.width === 0 &&
        rect.height === 0 &&
        computedStyle.position !== "fixed" &&
        computedStyle.position !== "sticky";
    if (hasNoBox) return false;

    return rectsIntersect(rect, rootRect);
};

/**
 * Creates a png dataUrl image from a given DOM element, with some filtering of
 * out-of-bounds elements and tooltips etc.
 *
 * With `fromTop`, the image is of `root` as if what it holds were scrolled to the top, wherever it
 * is scrolled to, so a scrolled layout doesn't lose the charts the image shows (the image is drawn
 * unscrolled). Without it, nodes are kept by where they are on the page, as they always have been.
 */
export default async (root: HTMLElement, { fromTop = false }: { fromTop?: boolean } = {}) => {
    const bounds = root.getBoundingClientRect();
    const aspect = bounds.width / bounds.height;
    const dataUrl = await toPng(root, {
        canvasWidth: 250,
        canvasHeight: 250 / aspect,
        // pixelRatio: 1, //makes very blurry
        filter: (node) => {
            if (!(node instanceof HTMLElement)) {
                // ostensible 'never' according to the types, but that's not accurate
                return true;
            }
            return shouldIncludeCaptureNode(node, root, bounds, fromTop);
        },
    });
    return dataUrl;
};
