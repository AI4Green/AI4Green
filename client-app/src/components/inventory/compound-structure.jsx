import {
  Box,
  Flex,
  Image,
  Popover,
  PopoverArrow,
  PopoverBody,
  PopoverContent,
  PopoverTrigger,
  Portal,
} from "@chakra-ui/react";
import { useState } from "react";
import { INV, Muted, focusRing } from "./ui.jsx";

// the drawings are 280 x 200 (services/structure_image.py), shown at these sizes
const SIZES = {
  sm: { w: "210px", h: "150px" },
  md: { w: "252px", h: "180px" },
};

/**
 * A compound's structure drawing on a white card. The image is an SVG drawn by
 * the backend and loaded through <img>, so nothing in it can run. The card
 * keeps its size while loading, so the layout doesn't shift.
 * @param {object} props
 * @param {string} props.src The image URL, from structureImageUrl.
 * @param {string} props.name The compound name, for the alt text.
 * @param {"sm" | "md"} [props.size] The card size.
 */
export function CompoundStructure({ src, name, size = "md", ...props }) {
  const [failed, setFailed] = useState(false);
  const { w, h } = SIZES[size];

  return (
    <Flex
      w={w}
      h={h}
      flexShrink={0}
      align="center"
      justify="center"
      bg="white"
      border="1px solid"
      borderColor={INV.line}
      borderRadius="8px"
      {...props}
    >
      {failed ? (
        <Muted>No structure available</Muted>
      ) : (
        <Image
          src={src}
          alt={`Structure of ${name}`}
          w="100%"
          h="100%"
          objectFit="contain"
          loading="lazy"
          onError={() => setFailed(true)}
        />
      )}
    </Flex>
  );
}

/**
 * Shows a compound's structure in a small card when the user hovers over or
 * focuses `children` (the compound name). The image isn't requested until the
 * card first opens.
 * @param {object} props
 * @param {string} props.src The image URL, from structureImageUrl.
 * @param {string} props.name The compound name.
 * @param {import("react").ReactNode} props.children The trigger content.
 */
export function StructurePopover({ src, name, children }) {
  return (
    <Popover
      trigger="hover"
      placement="right-start"
      openDelay={250}
      closeDelay={100}
      isLazy
      lazyBehavior="keepMounted"
    >
      <PopoverTrigger>
        <Box
          as="span"
          display="inline-block"
          tabIndex={0}
          cursor="help"
          borderRadius="2px"
          _focusVisible={focusRing}
        >
          {children}
        </Box>
      </PopoverTrigger>
      <Portal>
        <PopoverContent
          w="auto"
          border="1px solid"
          borderColor={INV.lineStrong}
          borderRadius="10px"
          boxShadow="0 6px 20px rgba(0, 0, 0, 0.12)"
          _focus={{ boxShadow: "0 6px 20px rgba(0, 0, 0, 0.12)" }}
        >
          <PopoverArrow />
          <PopoverBody p="8px">
            <CompoundStructure src={src} name={name} size="sm" border="none" />
          </PopoverBody>
        </PopoverContent>
      </Portal>
    </Popover>
  );
}
