import { Box, HStack, Heading, Spinner, Text } from "@chakra-ui/react";
import { INV, InvButton, Muted } from "components/inventory/ui";
import { useEffect, useState } from "react";
import { FaCheck, FaCopy } from "react-icons/fa";

// how long "Copied" shows after copying
const COPIED_DURATION_MS = 2000;

/**
 * Read-only procedure text, written by the backend from the machine-readable
 * method, workup or purification, with a button to copy it. The text is shown
 * as plain text, never as HTML.
 * @param {{
 *   title: string,
 *   swr: { data?: { text: string }, error?: Error },
 *   emptyMessage: string,
 * }} props `swr` is the result of a procedure text hook.
 */
export const ProcedurePreview = ({ title, swr, emptyMessage }) => {
  const [copied, setCopied] = useState(false);
  const text = swr.data?.text ?? "";

  useEffect(() => {
    if (!copied) return undefined;
    const timeout = setTimeout(() => setCopied(false), COPIED_DURATION_MS);
    return () => clearTimeout(timeout);
  }, [copied]);

  const handleCopy = async () => {
    try {
      await navigator.clipboard.writeText(text);
      setCopied(true);
    } catch (e) {
      // clipboard access can be refused (e.g. an insecure origin); the text
      // can still be selected and copied by hand
      console.error(e);
    }
  };

  let body;
  if (swr.error) {
    body = <Muted fontSize="13px">Couldn't write the procedure text.</Muted>;
  } else if (!swr.data) {
    body = <Spinner size="sm" aria-label="Loading procedure text" />;
  } else if (!text) {
    body = <Muted fontSize="13px">{emptyMessage}</Muted>;
  } else {
    body = (
      <Text m={0} fontSize="14px" lineHeight="1.6" whiteSpace="pre-wrap">
        {text}
      </Text>
    );
  }

  return (
    <Box
      as="section"
      aria-label={title}
      bg={INV.sub}
      border="1px solid"
      borderColor={INV.subLine}
      borderRadius="12px"
      px="14px"
      py="10px"
    >
      <HStack justify="space-between" mb="6px">
        <Heading
          as="h4"
          m={0}
          fontSize="13px"
          fontWeight={600}
          color={INV.muted}
        >
          {title}
        </Heading>
        {text && (
          <InvButton
            minH="28px"
            h="28px"
            fontSize="12px"
            leftIcon={copied ? <FaCheck /> : <FaCopy />}
            onClick={handleCopy}
            aria-live="polite"
          >
            {copied ? "Copied" : "Copy"}
          </InvButton>
        )}
      </HStack>
      {body}
    </Box>
  );
};
